"""Exploratory alignment perturbation. All screening and fitting uses development data."""
from pathlib import Path
import sys,os,csv,io
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *

i,j=pairsel(g)
G=np.sign(z[i]-z[j])
assert len(i)==1103
def statistics(t,perm=None):
    D=x.shape[1]
    h=np.zeros((D,D));rhs=np.zeros(D);tot=0.
    for site,(X,yy,ix) in blocks.items():
        valid=yy if perm is None else yy[perm[site]]
        s=rr.suff(X,valid,t)
        if s is None:continue
        h+=s[0]*s[2];rhs+=s[1]*s[2];tot+=s[2]
    return h/tot+np.eye(D),rhs/tot
def fitv(s,k):
    return np.linalg.solve(s[0][np.ix_(k,k)],s[1][k])
def wins(ss,L,R):
    return [c.vote(G[:,k]@fitv(s,k)) for s,k in zip(ss,[L,R])]
def aligned(a,p):
    return ((1+a*p)*.5).mean()
def screen():
    rng=np.random.default_rng(2026122303)
    scores=[];keys=[];nrep=9999;d=x.shape[1]
    for t in range(2):
        # With fixed class counts the cross-class signed sum is a sum of positive-sample row totals.
        stats=np.zeros((nrep+1,d));tot=0.
        for site,(D,yy,idx) in blocks.items():
            m=int(yy[:,t].sum());n=len(yy)-m
            if m*n==0:continue
            H=rng.permuted(np.broadcast_to(yy[:,t],(nrep,len(yy))),axis=1)
            Y=np.vstack((yy[:,t],H))
            assert np.all(Y.sum(1)==m)
            stats+=(Y@D.sum(1))/(m+n);tot+=m*n/(m+n)
        stats/=tot
        assert np.allclose(stats[0],statistics(t)[1],rtol=0,atol=1.e-12)
        p=(1+(abs(stats[1:])>=abs(stats[0])-1.e-12).sum(0))/(1+nrep)
        o=p.argsort();q=np.empty_like(p);q[o]=np.minimum.accumulate((p[o]*d/np.arange(1,d+1))[::-1])[::-1].clip(0,1)
        keys.append(np.flatnonzero(q<=.05));scores.extend([['AP'[t],nm[k],stats[0,k],p[k],q[k],int(q[k]<=.05)]for k in range(d)])
        print('AP'[t],len(keys[-1]),np.round([p.min(),q.min()],6),nm[keys[-1]],flush=True)
    tab('02_screen.csv','target symbol development_mean p_raw q_BH selected',scores)
    if all(len(k)>0 for k in keys):
        sel=wins([statistics(t)for t in range(2)],*keys)
        print('Screened W',aligned(*sel))
        tab('02_screened_w.csv','n_A n_P shared W',[[*map(len,keys),len(np.intersect1d(*keys)),aligned(*sel)]])
def perturb():
    k=np.arange(118)
    rng=np.random.default_rng(2026122302);nr=500
    s0=[statistics(t)for t in range(2)]
    for t in range(2):assert np.allclose(fitv(s0[t],k),frozen[t],atol=1.e-12,rtol=0.)
    assert np.array_equal(np.stack(wins(s0,k,k)),U[:,i,j])
    draw=[]
    def shuf():
        return {s:rng.permutation(len(a))for s,(_,a,_)in blocks.items()}
    for n in range(nr):
        ix=rng.permutation(k);a,d=ix[:59],ix[59:]
        p=shuf();q=shuf()
        sa=statistics(0,p)
        for name,ss in [('observed',s0),('joint',[sa,statistics(1,p)]),('separate',[sa,statistics(1,q)])]:
            full=aligned(*wins(ss,k,k))
            h,j0=wins(ss,a,a);l,f=wins(ss,d,d)
            same=(aligned(h,j0)+aligned(l,f))/2
            apart=(aligned(h,f)+aligned(l,j0))/2
            draw.append([n+1,name,full,same,apart,same-apart])
    head=['full118','both_same59','disjoint59','shared_minus_disjoint']
    tab('02_perturb_draws.csv','round assignment '+' '.join(head),draw)
    summary=[]
    v=np.array([r[2:]for r in draw]).reshape(nr,3,4)
    for name,vals in zip(['observed','joint','separate','joint_minus_separate'],[v[:,0],v[:,1],v[:,2],v[:,1]-v[:,2]]):
        for f,h in enumerate(head):
            summary.append([name,h,nr,vals[:,f].mean(),*np.quantile(vals[:,f],[.025,.5,.975])])
            print(name,h,np.round(summary[-1][3:],5))
    tab('02_perturb_summary.csv','assignment input rounds mean q025 median q975',summary)
if __name__=='__main__':screen();perturb()
