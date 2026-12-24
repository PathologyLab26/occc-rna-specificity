from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
globals().update({k:v for k,v in runpy.run_path(str(here/'01_alignment.py')).items()if not k.startswith('__')and k!='main'})

import time
past=load(QA/'08_开发重抽计数与估计.npz')
R=past['n'];B=boot0(b);n=len(B)
assert R.shape==(10001,197)and B.shape==(10001,92)
train=[];ns=Counter(st)
for t in [0,1]:
    i,j=np.where((st[:,None]==st[None,:])&(y[:,t,None]==1)&(y[None,:,t]==0))
    train.append((i,j,np.sign(x[i]-x[j]),np.array([1./ns[v]for v in st[i]])))
def refit(t,k):
    i,j,D,wt=train[t]
    w=R[k,i]*R[k,j]*wt
    use=w>0;dw=D[use];ww=w[use]/w.sum()
    h=dw.T@(ww[:,None]*dw);h.flat[::len(h)+1]+=1
    u=np.linalg.solve(h,ww@dw)
    if k==0:assert np.max(abs(u-spec['w'][0,t,mask]))<1e-11
    if k in (0,1,18,483,5084,9876):
        temp={}
        for v in sorted(ns):
            ids=np.where(st==v)[0];ix=np.repeat(ids,R[k,ids])
            temp[v]=suff(np.sign(x[ix,None,:]-x[None,ix,:]),y[ix],t)
        assert max(abs(u-beta(temp,118)[0]))<1e-10
    return u
labels=['D','W']
est=np.zeros((n,2,2,3));tic=time.perf_counter()
for h in range(0,n,80):
    sl=slice(h,min(h+80,n))
    coef=[np.stack([refit(t,k)for k in range(sl.start,sl.stop)])for t in [0,1]]
    for j0,label in enumerate(labels):
        i,j=pairs(g,label);D=np.sign(z[i]-z[j])
        a,p=[vote(bb@D.T)for bb in coef]
        if h==0:assert np.array_equal(np.stack([a[0],p[0]]),s[0][:,i,j])
        weights=B[sl,i]*B[sl,j]
        for j1,w in enumerate([np.ones_like(weights),weights]):
            est[sl,j0,j1,:]=stats(a,p,w,label=='D')
assert np.allclose(est[:,0,:,0],past['same'])and np.isfinite(est).all()
rows=[]
for j0,label in enumerate(labels):
    for j1,who in enumerate(['training only','training + external']):
        for j2,measure in enumerate(['same','reference','excess']):
            a=est[:,j0,j1,j2];rows.append([label,who,measure,*ci(a,.025),np.median(a[1:])])
tab(Q/'12_model_sampling.csv',['contrast','resampled','measure','observed','q0125','q9875','n','median'],rows)
arrays(Q/'13_model_sampling.npz',est=est)
print('time',round(time.perf_counter()-tic,1),'seconds',[(r[0],r[1],list(np.round(r[3:6],4)))for r in rows if r[2]=='excess'])
