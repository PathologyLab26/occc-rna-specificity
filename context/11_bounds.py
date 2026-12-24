"""Exhaustive patient deletion bounds in the fixed restricted rectangle.
The marker used for reading the bounds is descriptive. There is no pairwise independence test."""
from pathlib import Path
import runpy
cfg=runpy.run_path(str(Path(__file__).parent/'01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
mask_all=np.ones(92,bool);dev_all=np.ones(197,bool)
def met(d,z):
 def f(t,i,j):
  return d[t][np.ix_((eg==i)&z,(eg==j)&z)]
 sa=.5+.25*(f(0,'10','00').mean()+f(0,'11','01').mean())
 sp=.5+.25*(f(1,'01','00').mean()+f(1,'11','10').mean())
 a=f(0,'10','01');p=f(1,'10','01')
 assert np.all(a*p!=0)
 ag=int((a==p).sum());wr=int(((a<0)&(p>0)).sum());right=int(((a>0)&(p<0)).sum())
 assert ag+wr+right==a.size
 return [sa,sp,(a>0).mean(),(p<0).mean(),ag/a.size],[*a.shape,a.size,int((a>0).sum()),int((p<0).sum()),right,wr,ag,int(((a==p)&(a==1)).sum()),int(((a==p)&(a==-1)).sum())]
names=['S_A','S_P','D_A','D_P','same_D']

mask=~bg['R'][1];a=mask&(eg=='10');p=mask&(eg=='01')
same=(d0[0][np.ix_(a,p)]==d0[1][np.ix_(a,p)]).astype(int)
assert same.shape==(18,14)and same.sum()==171
# For a fixed subset of the columns the best k rows are simply those with the smallest or the largest row totals.
def bounds(mat):
 na,nb=mat.shape;states=[]
 for ncol in range(1,nb+1):
  import itertools
  sets=np.array(list(itertools.combinations(range(nb),ncol)))
  mask=np.zeros((len(sets),nb),int)
  mask[np.arange(len(sets))[:,None],sets]=1
  totals=np.sort(mask@mat.T,axis=1)
  lows=np.cumsum(totals,axis=1).min(0)
  highs=np.cumsum(totals[:,::-1],axis=1).max(0)
  for r in range(1,na+1):
   states.append([na-r,nb-ncol,na+nb-r-ncol,r*ncol,lows[r-1],highs[r-1],lows[r-1]/(r*ncol),highs[r-1]/(r*ncol)])
 return states
bds=bounds(same)
table('21_rectangle.csv',['omit_A','omit_P','omit_n','pairs','min_same','max_same','min_rate','max_rate'],bds)
summary=[]
for how,rows0 in [('either',bds),('A only',[v for v in bds if v[1]==0]),('P only',[v for v in bds if v[0]==0])]:
 for k0 in sorted({v[2]for v in rows0}):
  temp=[v for v in rows0 if v[2]==k0]
  lo=min(temp,key=lambda v:v[6]);hi=max(temp,key=lambda v:v[7])
  summary.append([how,k0,lo[0],lo[1],lo[4],lo[3],lo[6],hi[0],hi[1],hi[5],hi[3],hi[7]])
 print(how,'first <= 0.5',min((int(v[2])for v in rows0 if v[6]<=.5),default=None))
table('22_bounds.csv',['omit_from','omit_total','min_drop_A','min_drop_P','min_numerator','min_denominator','min_rate','max_drop_A','max_drop_P','max_numerator','max_denominator','max_rate'],summary)
# Cross-check the first three deletion budgets by completely enumerating both axes.
import itertools
for k in range(4):
 sweep=[]
 for comb in itertools.combinations(range(32),k):
  ids0=~np.isin(np.arange(32),comb)
  sweep.append(same[np.ix_(ids0[:18],ids0[18:])].mean())
 assert abs(summary[k][6]-min(sweep))<1e-13 and abs(summary[k][11]-max(sweep))<1e-13
signs=np.sign
features=D['nm'][W['main']]
assert 'PTEN'in features and 'PIK3R1'not in features
ablate=[]
for removed in [[],['PTEN'],['PTEN','AKT1','AKT2']]:
 f=~np.isin(features,removed)
 assert int((~f).sum())==len(removed)
 for train,ok in [('all',dev_all),('noR',~bg['R'][0])]:
  start=D['x'][:,W['main']][:,f].astype(float)
  beta=[]
  for k in range(2):
   pos,neg=np.where((D['s'][:,None]==D['s'][None,:])&(ok&(D['y'][:,k]==1))[:,None]&(ok&(D['y'][:,k]==0))[None,:])
   xx=signs(start[pos]-start[neg]);ct=Counter(D['s'][ok]);ww=np.array([1/ct[s]for s in D['s'][pos]]);ww=ww/ww.sum()
   beta.append(np.linalg.solve((xx.T*ww)@xx+np.eye(f.sum()),ww@xx))
  coef=np.zeros((2,len(features)));coef[:,f]=np.stack(beta);dy=score(coef)
  for key,sel in [('all',mask_all),('noR',mask)]:
   ablate.append(['+'.join(removed)or 'none',f.sum(),train,key,*met(dy,sel)[0]])
table('23_RNA_inputs.csv',['omitted','retained','training','external',*names],ablate)
# H-vs-O source influence with each source absent on both sides
hgenes=set('E542K E545A E545D E545G E545K Q546E Q546K Q546L Q546R H1047L H1047R H1047Y'.split())
hotkeys={samp(r)for r in check if r['gene']=='PIK3CA'and r['VAG_PROTEIN_CHANGE'].removeprefix('p.')in hgenes}
is_h=np.array([samp(r)in hotkeys for r in keep]);is_p=D['y'][:,1]>0;held=D['s']
assert sum(is_h)==51 and sum(is_p)==81 and (is_h<=is_p).all()
data=D['x'][:,W['main']].astype(float)
source_out=[]
for removed in ['all',*sorted(set(held))]:
 for label,active,tag in [('P',dev_all,is_p),('H vs all others',dev_all,is_h),('H vs O',is_p,is_h)]:
  votes=[];nk=set();ns=0
  for s in sorted(set(held)-{removed}):
   vr=held==s;f=(held!=removed)&~vr&active;g=vr&is_p
   i,j=np.where((g&is_h)[:,None]&(g&~is_h)[None,:]&(D['y'][:,0,None]==D['y'][None,:,0]))
   if not len(i):continue
   idx,ndx=np.where((f&tag)[:,None]&(f&~tag)[None,:]&(held[:,None]==held[None,:]))
   tr=np.sign(data[idx]-data[ndx])
   sc=Counter(held[f]);w=np.array([1/sc[x]for x in held[idx]]);w=w/w.sum()
   fit0=np.linalg.solve((tr.T*w)@tr+np.eye(118),w@tr)
   margin=np.sign(data[i]-data[j])@fit0;dec=.5+.5*np.where(abs(margin)<=1e-12,0,np.sign(margin))
   votes+=list(dec);nk.update(i);nk.update(j);ns+=1
  source_out.append([removed,label,ns,len(nk),len(votes),sum(votes),np.mean(votes)])
assert [q0[5]for q0 in source_out[:3]]==[89,149,141]
table('24_target_exclude.csv',['source_removed_entirely','train','test_sources','patients','pairs','wins','rate'],source_out)
