"""Post hoc checks on the shared RNA rule, case definitions and model selection.
Run run.py full or all, then run_context.py first. The evaluation labels are never sent to glmnet.
"""
from pathlib import Path
import argparse, os, sys, io, csv, subprocess, shutil, runpy, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from verify import compare,table,validate
for t in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[t]='1'
import numpy as np
from scipy.stats import rankdata
if not __debug__:raise RuntimeError('Python assertions required')
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--data',type=Path,required=True)
parser.add_argument('--rscript',type=Path)
parser.add_argument('--workers',type=int,default=1,choices=range(1,5))
o=parser.parse_args()
rbin=o.rscript.resolve(strict=True)if o.rscript else shutil.which('Rscript')
if not rbin:parser.error('Provide --rscript')
data=o.data.resolve(strict=True);local=root/'local';out=local/'specificity'
out.mkdir(exist_ok=True,parents=True)
assert (local/'10_独立复核/08_开发重抽计数与估计.npz').is_file(), 'Run run.py full or all first'
validate('Sources',data,table(root/'support/inputs.csv'))
sys.argv=['context',str(data),str(local),str(local/'context')]
a0=runpy.run_path(str(root/'context/01_context.py'))
dm,em,labels,wo=[a0[k] for k in ['D','Z','Q','W']]
ix=wo['main'];genes=list(dm['nm'][ix]);s=dm['s']
x=dm['x'][:,ix];e=em['s92'][:,ix]
original=a0['readz']('10_独立复核/08_开发重抽计数与估计.npz')
num={'00':0,'10':1,'01':2,'11':3}
y=dm['y']@np.array([1,2]);g=np.array([num[z]for z in labels['g']])
assert len(x)==197 and len(g)==92 and np.bincount(g).tolist()==[29,19,14,30]
frozen=wo['w'][0][:,ix].T
assert np.allclose(frozen,a0['b0'].T,atol=1e-12,rtol=0)
assert genes==[f['feature']for f in table(root/'scorer/Supplementary_Data_1_RNA_rules.csv')]
def sl(x):
    return np.where(abs(x)<=1e-12,0,np.sign(x)).astype(np.int8)
def save(name,obs):
    stream=io.StringIO(newline='')
    w=csv.DictWriter(stream,fieldnames=list(obs[0]))
    w.writeheader()
    w.writerows(obs)
    f=out/name
    c=stream.getvalue().encode('utf-8-sig')
    if f.exists():assert f.read_bytes()==c, 'Use a clean location: '+str(f)
    else:f.write_bytes(c)
    print(name,len(obs),flush=True)
def indices(g):return [np.flatnonzero(g==k)for k in range(4)]
def bootfixed(features,groups,beta,counts):
    sel=sl(np.sign(features[:,None,:]-features[None,:,:])@beta)
    bins=indices(groups)
    def rate(i,j,t):
        u,v=bins[i],bins[j]
        h=sel[np.ix_(u,v)][:,:,t]
        return .5+.5*np.einsum('ij,ij->i',counts[:,u]@h,counts[:,v])/(len(u)*len(v))
    return np.column_stack([.5*(rate(1,0,0)+rate(3,2,0)),.5*(rate(2,0,1)+rate(3,1,1)),rate(1,2,0),rate(2,1,1)])
def pair_blocks(t):
    positive=(y==3 if t==2 else (y&(1<<t))>0)
    negative=(y==0 if t==2 else ~positive)
    for h in np.unique(s):
        ia=np.flatnonzero((s==h)&positive);ib=np.flatnonzero((s==h)&negative)
        if len(ia)*len(ib)>0:
            i=np.repeat(ia,len(ib));j=np.tile(ib,len(ia))
            yield i,j,np.sign(x[i]-x[j])
devcounts=original['n']
extcounts=np.vstack([np.ones(len(e)),a0['boot']]).astype(np.int16)
assert len(devcounts)==len(extcounts)==10001
start=time.time();L=len(devcounts)
def mk(t):
 blocks=list(pair_blocks(t))
 i,j,d=[np.concatenate([b[k] for b in blocks]) for k in [0,1,2]]
 # Recompute the source denominator after every exclusion. Sampling preserves source sizes.
 srcix=np.unique(s)
 byrow=np.searchsorted(srcix,s[i])
 eligible=np.isin(y,[3,0])if t==2 else np.ones(len(s),bool)
 mask=np.array([(s==u)&eligible for u in srcix],float)
 def den(z):return np.maximum((mask@z)[byrow],1)
 def fit(z):
  q=z[i]*z[j]/den(z)
  use=q>0;v=d[use]
  assert len(v)>0
  wt=q[use]/q.sum()
  h=(v.T*wt)@v
  h[np.diag_indices(len(h))]+=1.
  return np.linalg.solve(h,wt@v)
 return fit
F=[mk(t)for t in range(3)]
ii,jj=np.triu_indices(len(g),1)
p=np.where(g[ii]!=g[jj])[0]
ii,jj=ii[p],jj[p];delta=np.sign(e[ii]-e[jj])
def layers(a,b):
 return (np.where((g[ii]==a)&(g[jj]==b),1,np.where((g[ii]==b)&(g[jj]==a),-1,0))).astype(np.int8)
Lmat=np.stack([layers(1,0),layers(3,2),layers(2,0),layers(3,1),layers(1,2)],axis=0)
idx=np.where(Lmat.sum(0)!=0)[0];Lmat=Lmat[:,idx];ii,jj,delta=ii[idx],jj[idx],delta[idx]
assert np.array_equal(abs(Lmat).sum(1),[551,420,406,570,266])
coef=np.empty((L,118,4));rates=np.empty((L,4,5))
for i,c in enumerate(devcounts):
 a,b,u=[f(c) for f in F]
 coef[i]=np.stack([a,b,(a+b)*.5,u],axis=1)
 if i%2000==0:print(i,round(time.time()-start,2),flush=True)
assert np.max(abs(coef[0,:,:2]-frozen))<1e-12
for st in range(0,L,100):
 slc=slice(st,st+100);size=len(coef[slc])
 pred=sl(delta@coef[slc].transpose(1,0,2).reshape(118,-1)).reshape(len(ii),size,4)
 wt=extcounts[slc,ii]*extcounts[slc,jj]
 counts=abs(Lmat)@wt.T
 rates[slc]=(np.einsum('ij,jkl,kj->kli',Lmat.astype(float),pred,wt,optimize=True)/counts.T[:,None,:]+1)/2
def metric(q1,q2):
 return np.stack([rates[:,q1,:2].mean(1),rates[:,q2,2:4].mean(1),rates[:,q1,4],1-rates[:,q2,4]],axis=1)
labels4=['S_A','S_P','D_A','D_P']
def both(b):return np.column_stack([b,b])
summary=[]
def add(series,scope,method,m,level=.975):
    for key,a in zip(labels4,m.T):
        l,h=np.quantile(a[1:],[(1-level)/2,(1+level)/2])
        summary.append(dict(series=series,resampling=scope,method=method,measure=key,level=level,estimate=a[0],lower=l,upper=h,draws=len(a)-1))
original_rate=bootfixed(e,g,frozen,extcounts)
assert np.max(abs(metric(0,1)-original['metrics'][:,1,:,:2].transpose(0,2,1).reshape(L,4)))<1e-10
for scope,d,sh,db in [
    ('External',original_rate,bootfixed(e,g,both(coef[0,:,2]),extcounts),bootfixed(e,g,both(coef[0,:,3]),extcounts)),
    ('Both',metric(0,1),metric(2,2),metric(3,3))]:
    for name,m in [('Separate',d),('Mean',sh),('Both_vs_neither',db)]:add('Primary',scope,name,m)
    for name,m in [('Separate_minus_mean',d-sh),('Separate_minus_both_vs_neither',d-db)]:add('Primary',scope,name,m,.95)
norm=(frozen/np.linalg.norm(frozen,axis=0)).mean(1)
add('Primary','External','Unit_norm_mean',bootfixed(e,g,both(norm),extcounts))
op=frozen[:,0]-frozen[:,1]
add('Primary','External','Opposite',bootfixed(e,g,np.column_stack([op,-op]),extcounts))
# A recurrent series in a different clinical setting. Carry both rules and the arithmetic mean unchanged.
rc=labels['rec'];rg=np.array([num[z]for z in labels['gre'][rc]])
rexp=em['r29'][rc][:,ix]
assert len(rg)==27 and np.bincount(rg).tolist()==[3,7,3,14]
rng=np.random.default_rng(2026122314)
repc=np.ones((10001,len(rg)),np.int16)
for loc in indices(rg):
    repc[1:,loc]=rng.multinomial(len(loc),np.ones(len(loc))/len(loc),10000)
r0=bootfixed(rexp,rg,frozen,repc);rs=bootfixed(rexp,rg,both(frozen.mean(1)),repc)
for nm,d,lv in [('Separate',r0,.975),('Mean',rs,.975),('Separate_minus_mean',r0-rs,.95)]:
    add('Recurrent','External',nm,d,lv)
print('Recurrent',r0[0],rs[0],flush=True)
save('01_concordance.csv',summary)
profile=[]
for name,kls,b0 in [('Full',None,None),('OmitSource',list(np.unique(s)),None),('Category',['ARID1A','PIK3CA','Joint'],None)]:
    for key in (kls or ['None']):
        inc=np.ones(len(s),bool)
        if name=='OmitSource':inc=s!=key
        if name=='Category':
            for gene,typ in [('ARID1A',['Nonsense','Frameshift indel']),('PIK3CA',['Missense'])]:
                if key not in ('Joint',gene):continue
                have={t['TARGET_NAME']for t in a0['check'] if t['gene']==gene and t['variant_class']in typ}
                inc &= np.array([t[gene]=='0'or t['TARGET_NAME']in have for t in a0['keep']])
        if name=='Category':
            assert inc.sum()=={'ARID1A':194,'PIK3CA':192,'Joint':189}[key]
        beta=np.column_stack([f(inc.astype(np.int16))for f in F])
        for algo,mat in [('Separate',beta[:,:2]),('Mean',both(beta[:,:2].mean(1))),('Both_vs_neither',both(beta[:,2]))]:
            val=bootfixed(e,g,mat,extcounts[:1])[0]
            profile.append(dict(check=name,condition=key,retained=int(inc.sum()),method=algo,**dict(zip(labels4,val))))
save('02_training.csv',profile)
# All opposite single-record comparisons. Codes 0 neither correct, 1 A only, 2 P only, 3 both.
pats=indices(g);ia,ip=pats[1:3]
margin=np.sign(e[ia,None,:]-e[None,ip,:])
cof=np.column_stack([frozen,frozen.mean(1),coef[0,:,3],op])
v=sl(margin@cof)
assert (v!=0).all()
q=v[:,:,0];r=v[:,:,1]
same=(q==r)
assert (same.sum(),(q>0).sum(),(r<0).sum())==(181,147,158)
def binary(m,n):return ((m>0)*1+(n<0)*2).ravel()
key=['Separate','Mean','Both_vs_neither','Opposite']
cc=np.column_stack([binary(q,r),binary(v[:,:,2],v[:,:,2]),binary(v[:,:,3],v[:,:,3]),binary(v[:,:,4],-v[:,:,4])])
save('03_direct_grid.csv',[dict(A_row=1+t//14,P_column=1+t%14,**dict(zip(key,row)))for t,row in enumerate(cc)])
def cases(q):
    return np.sum((extcounts[:,ia].astype(float)@q.reshape(19,14))*extcounts[:,ip],axis=1)
both_right=cases(cc[:,0]==3);both_wrong=cases(cc[:,0]==0)
b=both_right+both_wrong;assert np.all(b>0)
decomp=[]
for label,val in [('Different',b/266),('Same',1-b/266),('Both_correct',both_right/266),('Both_wrong',both_wrong/266),('Net',(both_right-both_wrong)/266),('Conditional',both_right/b)]:
    lo,hi=np.quantile(val[1:],[.025,.975])
    decomp.append(dict(name=label,estimate=val[0],lower95=lo,upper95=hi))
save('04_decomposition.csv',decomp)
# Repeated source deletion and within-source patient resampling. Recompute both targets.
B=500
sites=sorted(set(s))
devdata=np.column_stack([np.searchsorted(sites,s)+1, y%2, y//2,x])
stdin=io.BytesIO()
np.savetxt(stdin,devdata,delimiter=',',fmt='%.17g')
cnt=devcounts[1:B+1]
assert len(cnt)==B and all((cnt[:,s==v].sum(1)==(s==v).sum()).all() for v in sites)
ids=np.stack([np.repeat(1+np.arange(len(x)),z)for z in cnt])
assert ids.shape==(B,197)
def runrep(ds):
    inp=io.BytesIO()
    np.savetxt(inp,ds,delimiter=',',fmt='%d')
    r=subprocess.run([str(rbin),'--vanilla',str(root/'specificity/elastic_stability.R'),str(len(ds))],
        input=stdin.getvalue()+inp.getvalue(),capture_output=True)
    if r.stderr:print(r.stderr.decode(errors='replace')[:1000],file=sys.stderr)
    r.check_returncode()
    qq=np.loadtxt(io.BytesIO(r.stdout),delimiter=',')
    assert qq.shape==((len(ds)+9)*2,243)
    return qq
with ThreadPoolExecutor(max_workers=o.workers) as pool:
    parts=list(pool.map(runrep,np.array_split(ids,o.workers)))
stack=[parts[0][:18]]
for q0 in parts:
    assert np.allclose(q0[:18],stack[0])
    stack.append(q0[18:])
models=np.vstack(stack)
models[18:,0]=np.repeat(np.arange(1,B+1),2)
assert models.shape==((B+9)*2,243)
z=2*(rankdata(e,axis=1,method='average')-1)/117-1
dn=[];omitted=[]
for row in models:
    k,j=map(int,row[:2])
    fix,sel,devmin,sd,dev0=row[2:7]
    for typ,alpha,beta in [('Reselect',sel,row[7:125]),('Fixed',fix,row[125:])]:
        names=[nm for nm,b in zip(genes,beta)if b!=0]
        f=z@beta
        dd=sl(f[pats[j]][:,None]-f[pats[3-j]][None,:])
        site='Full' if k==-8 else sites[k+7] if k<=0 else ''
        if k==-8 and j==2:
            assert names==['BRCA1','FOXO1']and (dd>0).sum()==215
        rec=dict(omit=site,replicate=max(0,k),target='AP'[j-1],penalty=typ,lam=alpha,features=len(names),
             BRCA1=int('BRCA1'in names),FOXO1=int('FOXO1'in names),exact_pair=int(set(names)=={'BRCA1','FOXO1'}),
             min_deviance=devmin,se_at_min=sd,dev_high_lambda=dev0,
             D_wins=int((dd>0).sum()),D_ties=int((dd==0).sum()),D_pairs=dd.size,D_rate=.5+.5*dd.mean())
        dn.append(rec)
        if k<=0:omitted.append(dict(**rec,selected='|'.join(names)))
save('05_omissions.csv',omitted)
save('06_reselection.csv',[t for t in dn if t['replicate']])
res=[]
for typ in ['Omit','Resample']:
    for nm in 'AP':
        for how in ['Reselect','Fixed']:
            a=[t for t in dn if t['target']==nm and t['penalty']==how and t['omit']!='Full' and (t['replicate']>0)==(typ=='Resample')]
            qs=np.quantile([t['D_rate']for t in a],[.25,.5,.75])
            res.append(dict(design=typ,target=nm,penalty=how,number=len(a),
                all_ties=sum(t['D_ties']==266 for t in a),intercept_only=sum(t['features']==0 for t in a),
                median_features=np.median([t['features'] for t in a]),
                includes_BRCA1_FOXO1=sum(t['BRCA1']*t['FOXO1'] for t in a),
                exactly_BRCA1_FOXO1=sum(t['exact_pair'] for t in a),D_Q1=qs[0],D_median=qs[1],D_Q3=qs[2]))
save('07_stability.csv',res)
# Additional comparisons with a common, explicitly identified reference in five DNA series.
# Recalculate Newcombe score-difference intervals and check against the overlapping R results.
def four_groups(base):
    from math import hypot,sqrt
    from statistics import NormalDist
    z=NormalDist().inv_cdf(.975)
    def wil(k,n):
        p=k/n
        d=1+z*z/n
        v=z*sqrt(p*(1-p)/n+z*z/(4*n*n))
        return p,(p+z*z/(2*n)-v)/d,(p+z*z/(2*n)+v)/d
    recs=sum((table(base/s)for s in ['01_groups.csv','07_DNA.csv','08_CGMH.csv']),[])
    rtable=table(base/'20_descriptive_differences.csv')
    labels={'10':'A_only','01':'P_only','11':'Both','00':'Neither'}
    result=[]
    for c,scope in [('Bolton','DNA set'),('Struzinska','DNA set'),('Chao','reported plus PTEN coding'),
                    ('MSK-50K','one primary'),('Ye','listed IDs only')]:
        z0={q['AP']:(int(q['either_extra']),int(q['n'])) for q in recs if (q['cohort'],q['scope'])==(c,scope)}
        assert sum(z0[t][1]for t in labels)==z0['all'][1]
        for a,b in [('10','01'),('10','00'),('01','00'),('11','00')]:
            k,n=z0[a];j,l=z0[b]
            p,lp,hp=wil(k,n);q,lq,hq=wil(j,l)
            delta=p-q
            lo,hi=delta-hypot(p-lp,hq-q),delta+hypot(hp-p,q-lq)
            if a=='10':
                r,=[t for t in rtable if (t['cohort'],t['scope'],t['left'],t['right'])==(c,scope,a,b)]
                assert max(abs(float(r[t])-u)for t,u in zip(['difference','lo95','hi95'],[delta,lo,hi]))<1e-10
            result.append(dict(series=c,definition=scope,first=labels[a],reference=labels[b],
                           first_extra=k,first_n=n,reference_extra=j,reference_n=l,
                           first_rate=p,reference_rate=q,delta=delta,lower95=lo,upper95=hi))
    return result
save('08_references.csv',four_groups(local/'context'))
checkdir=root/'reference/specificity'
refs=sorted(checkdir.glob('*.csv'))
if refs:
    assert len(refs)==8
    same=sum(compare(p,out/p.name) for p in refs)
    print('Specificity CSVs passed',len(refs),'including',same,'byte-identical files')
print('Analysis time',round(time.time()-start,1))
