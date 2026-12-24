from pathlib import Path
import sys,os
home=Path(__file__).resolve().parent
X=home.parent
sys.path.insert(0,str(home))
sys.path.insert(0,str(X/'core'))
from eval6 import *
from ridge6 import blocks,fit,beta,suff
REV=home.parent/'local'
Q=REV/'02_追加核验'
q,b=inputs()
dev=load(IN/'06_仅开发.npz')
spec=load(DEV/'05_开发规则.npz')
xx=load(IN/'09_匿名外部RNA.npz')
mask=spec['main']
x=dev['x'][:,mask].astype(float)
z=xx['s92'][:,mask].astype(float)
y=dev['y']
st=dev['s']
assert mask.sum()==118
assert np.array_equal(dev['nm'],spec['nm'])and np.array_equal(xx['nm'],dev['nm'])
s,names=preds()
r,nr=preds('r29')
assert nr==names and names[0]=='main'
g=q['g']
ii=q['rec']
cases=[('primary',g,s[0],boot0(b)),('rec27',q['gre'][ii],r[0][:,ii][:,:,ii],None),('rec29',q['gre'],r[0],None)]
def pairs(g,name):
    i,j=np.triu_indices(len(g),1)
    if name=='D':
        a,c=[np.where(g==k)[0]for k in ['10','01']]
        return np.repeat(a,len(c)),np.tile(c,len(a))
    keep=g[i]==g[j]
    if name in GRP:keep&=(g[i]==name)
    else:assert name=='W'
    return i[keep],j[keep]
def index(g,i,j):
    return len(set(i)|set(j))
def boot(g,seed):
    a=np.ones((10001,len(g)),dtype=np.int16)
    rng=np.random.default_rng(seed)
    for group in GRP:
        idx=np.flatnonzero(g==group)
        if len(idx):a[1:,idx]=rng.multinomial(len(idx),np.repeat(1/len(idx),len(idx)),size=10000)
    return a.astype(float)
def stats(A,P,wt,direct):
    A=A.astype(float);P=P.astype(float)
    den=wt.sum(-1)
    sel=(1+div((wt*(A*P)).sum(-1),den))/2
    center=.5*(1+div((wt*A).sum(-1),den)*div((wt*P).sum(-1),den)) if direct else sel*0+.5
    return np.stack([sel,center,sel-center],axis=-1)
def vals(U,grp,name,B,m=None):
    i,j=pairs(grp,name)
    if m is not None:i,j=i[m[i,j]],j[m[i,j]]
    a,p=U[:,i,j];N=len(i)
    if N==0:return [0,0,0,0,0],np.full((len(B),3),np.nan)
    data=np.vstack([stats(a,p,w[:,i]*w[:,j],name=='D')for w in np.array_split(B,1+len(B)//512)])
    return [index(grp,i,j),N,int((a*p>0).sum()),int((a*p<0).sum()),int((a*p==0).sum())],data
def inference(U,grp,observed,seed):
    # Simultaneous re-indexing of rows and columns preserves every edge.
    N=99999
    rng=np.random.default_rng(seed)
    all_ind=np.arange(len(grp),dtype=np.int16)
    per=np.tile(all_ind,(N,1))
    for v in GRP:
        part=np.where(grp==v)[0]
        per[:,part]=part[np.argsort(rng.random((N,len(part))),axis=1)]
    assert np.all(grp[per]==grp) and (np.sort(per,axis=1)==all_ind).all()
    sims=[]
    out=[]
    for k in ('D','W'):
        i,j=pairs(grp,k)
        a=U[0,i,j].astype(float)
        proj=U[1]
        scores=np.concatenate([((proj[t[:,i],t[:,j]]@a)/len(i)+1)/2 for t in np.array_split(per,120)])
        same,mid,d=observed[k][0,:]
        assert abs(scores.mean()-mid)<.008
        delta=abs(d)
        tail=int(np.count_nonzero(abs(scores-mid)>=delta-1e-12))
        p=(1+tail)/(1+N)
        sims.append(scores);out.append([k,N,mid,scores.mean(),*np.quantile(scores,[.025,.975]),tail,p])
    ps=np.array([r[-1]for r in out]);adj=np.maximum(ps,np.minimum(1,2*ps.min()))
    for i,j in enumerate(adj):out[i].append(j)
    return out,np.array(sims)
def loo(B,U,grp):
    # All comparisons involving a deleted patient are removed.
    mat=np.vstack([np.ones(len(grp)),1-np.eye(len(grp))])
    return {k:vals(U,grp,k,mat)[1][1:]for k in ['D','W']}
def summarize(U,grp,name,B,tag,k):
    counts,arr=vals(U,grp,name,B)
    # Descriptive 95% per smaller stratum. Two principal post hoc contrasts each 97.5%.
    alpha=.025 if name in ['D','W']else .05
    return [tag,k,name,*counts,*arr[0,:],1-alpha,*ci(arr[:,0],alpha)[1:],*ci(arr[:,2],alpha)[1:]],arr

def main():
    test=[];sub=[];deleted=[];flags=[];devset=[];alls={}
    for ac,(tag,h,U,B) in enumerate(cases):
        if B is None:B=boot(h,2026122310+ac)
        obs={}
        assert np.all(U==-U.transpose(0,2,1))
        for k in ['D','W',*GRP]:
            row,obs[k]=summarize(U,h,k,B,tag,'main')
            sub.append(row)
        if tag=='primary':
            assert sub[0][3:7]==[33,266,181,85]and sub[1][3:5]==[92,1103]
        out,tmp=inference(U,h,obs,2026122307+ac)
        test.extend([[tag,*r]for r in out]);alls[tag+'_perms']=tmp
        for k,v in loo(B,U,h).items():
            deleted.append([tag,k,*np.nanmin(v,axis=0),*np.nanmax(v,axis=0)])
        for k in ['D','W']:alls[tag+'_'+k]=obs[k]
    H=['series','model','comparison','participants','pairs','same','opposite','tie','same_rate','expected','excess','level','lo_same','hi_same','valid_same','lo_excess','hi_excess','valid_excess']
    tab(Q/'01_alignment.csv',H,sub)
    tab(Q/'02_random_relink.csv',['series','comparison','permutations','expected','sim_mean','sim_q025','sim_q975','abs_tail','p','p_holm'],test)
    tab(Q/'03_leave1.csv',['series','comparison','min_same','min_expected','min_excess','max_same','max_expected','max_excess'],deleted)
    arrays(Q/'01_alignment_draws.npz',**alls)
    dd=abs(q['pur'][:,None]-q['pur'])
    dep=q['dep']
    ma=[('main',None),('fraction_known',np.isfinite(dd)),('within10',dd<=10),('within5',dd<=5),('depth125',np.maximum.outer(dep,dep)/np.minimum.outer(dep,dep)<=1.25),('noTP53',~np.logical_or.outer(q['tp'],q['tp'])),('noTextP',~np.logical_or.outer(q['ptype'],q['ptype']))]
    for tag,m in ma:
        for k in ['D','W']:
            counts,a=vals(s[0],g,k,boot0(b),m)
            flags.append([tag,k,*counts,*a[0,:],*ci(a[:,0])[1:],*ci(a[:,2])[1:]])
    for tag in ['noCOEUR','self','equal','141','139','five','fixed']:
        for k in ['D','W']:
            counts,a=vals(s[names.index(tag)],g,k,boot0(b))
            flags.append([tag,k,*counts,*a[0,:],*ci(a[:,0])[1:],*ci(a[:,2])[1:]])
    tab(Q/'04_sensitivity.csv',['setting',*H[2:11],*H[12:]],flags)
    ft=load(DEV/'06_来源留出系数.npz')
    for idx,source0 in enumerate(ft['source']):
        sel=st==source0
        h=np.array([str(int(a))+str(int(p))for a,p in y[sel]])
        X=x[sel]
        U=vote((np.sign(X[:,None,:]-X[None,:,:])@ft['main'][:,idx].T).transpose(2,0,1))
        for k in ['D','W']:
            counts,a=vals(U,h,k,np.ones((1,len(h))))
            devset.append([source0,len(h),k,*counts,*a[0,:]])
    tab(Q/'05_heldout_sites.csv',['site','n',*H[2:11]],devset)
    print('primary and separate series')
    for v in sub:
        if v[2]in['D','W']:print(v[:8],np.round(v[8:14],4),np.round(v[15:17],4))
    print(test)
if __name__=='__main__':main()
