"""Score the post hoc direct classifier against both original rules on identical D pairs."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
POST=X/'12_事后直接比较对照'
check(POST/'06_事后训练记录.json')
r=load(POST/'04_事后对照方向.npz');q,b=inputs();B=boot0(b);sc=[];diff=[];pairs=[]
titles=['Direct task','Direct task without COEUR']
def store(scope,desc,w,vals,refs):
    for i,tag in enumerate(titles):
        v=vals[:,i];z=(v+1)*.5
        score=w@z/w.sum(1) if w is not None else [np.mean(z)]
        sc.append([scope,tag,'External only'if w is not None else'Descriptive only',len(v),sum(v==1),sum(v==0),sum(v==-1),*ci(np.array(score))])
        for name,old in refs.items():
            gain=np.sum((v>0)&(old<0));loss=np.sum((v<0)&(old>0))
            assert np.all(v!=0)and np.all(old!=0) and abs((gain-loss)/len(v)-np.mean((v-old)/2))<1e-14
            d=(v-old)*.5
            values=w@d/w.sum(1) if w is not None else [np.mean(d)]
            diff.append([scope,tag,name,len(v),gain,loss,*ci(np.array(values))])
for k,g in [('s92',q['g']),('r29',q['gre'])]:
    a,c=sets(g,0)['D'];I,Jj=np.meshgrid(a,c,indexing='ij');i,j=I.ravel(),Jj.ravel()
    assert len(i)==(266 if k=='s92'else 21)
    if k=='r29':assert q['rec'][i].all()and q['rec'][j].all()
    y=preds(k)[0][0].astype(int)
    old={'ARID1A':y[0,i,j],'PIK3CA':-y[1,i,j]}
    assert [np.sum(v==1)for v in old.values()]==([147,158]if k=='s92'else [7,16])
    mat=np.zeros((len(g),len(g),2),int);mat[r[k+'i'],r[k+'j']]=r[k+'pred'];mat-=mat.transpose(1,0,2).copy()
    v=mat[i,j]
    w=B[:,i]*B[:,j] if k=='s92'else None
    if w is not None:
        assert (w.sum(1)==266).all()
        I0,J0,counts,pre=i,j,w,v.copy()
    store(k,None,w,v,old)
    for label,h in old.items():
        temp=load(EV/'10_主外部重抽.npz')
        if k=='s92':assert np.allclose(w@((h+1)*.5)/266,temp[label[0]+'D'],atol=1e-14,rtol=0)
# Same 10,000 complete-patient draws as the post hoc retraining of both primary rules.
dev=load(IN/'06_仅开发.npz');M=load(DEV/'05_开发规则.npz')['main']
z=dev['x'][:,M].astype(float);te=load(IN/'09_匿名外部RNA.npz')['s92'][:,M].astype(float)
test=np.sign(te[I0]-te[J0])
joint=load(QA/'08_开发重抽计数与估计.npz');R=joint['n'].astype(int)
assert list(joint['names'])==['S','D','T','T-D']and R.shape==(10001,197)
source=dev['s'];g=dev['y'][:,0]-dev['y'][:,1].astype(int)
A,C=np.where((g[:,None]==1)&(g[None,:]==-1)&(source[:,None]==source[None,:]))
assert len(A)==367 and len(np.unique(np.r_[A,C]))==65
x=np.sign(z[A]-z[C]);sid=np.searchsorted(np.unique(source),source)
nS=1+max(sid);lengths=np.stack([R[:,(sid==s)&(g!=0)].sum(1)for s in range(nS)],1)
exe=[];allres=[];record=[]
for remove,tag in enumerate(titles):
    keep=np.ones(len(x),dtype=bool)if not remove else source[A]!='COEUR'
    assert keep.sum()==(367 if not remove else 45)
    new=np.full(len(R),np.nan);info=np.zeros((len(R),3),np.int32)
    for start in range(0,len(R),128):
        pts=[]
        for m in range(start,min(start+128,len(R))):
            f=R[m,A]*R[m,C]*keep
            mask=f>0
            info[m]=[len(np.unique(source[A[mask]])),np.sum(R[m,np.unique(np.r_[A[mask],C[mask]])]),f.sum()]
            if not np.any(mask):continue
            design=x[mask];w=f[mask]/lengths[m,sid[A[mask]]];w/=w.sum()
            zz=design.T@(w[:,None]*design)+np.eye(118)
            fit=np.linalg.solve(zz,w@design)
            if m in (0,8,101,999,4493,7184,9921):
                ii=np.repeat(np.arange(197),R[m]);ii=ii[(g[ii]!=0)&(True if not remove else source[ii]!='COEUR')]
                sd=source[ii];A0,C0=np.where((g[ii,None]==1)&(g[None,ii]==-1)&(sd[:,None]==sd[None,:]))
                w0=np.sqrt(1.0/np.bincount(sid[ii])[sid[ii[A0]]]);w0/=np.linalg.norm(w0)
                yy=np.sign(z[ii[A0]]-z[ii[C0]])
                checkb=np.linalg.lstsq(np.vstack([w0[:,None]*yy,np.eye(118)]),np.r_[w0,np.zeros(118)],rcond=None)[0]
                assert max(abs(checkb-fit))<1e-12
            pts.append((m,fit))
        if not pts:continue
        idx=np.array([i for i,j in pts]);votes=vote(np.stack([u for i,u in pts])@test.T)
        if start==0:assert np.array_equal(votes[0],pre[:,remove])
        new[idx]=((1.+votes)*.5*counts[idx]).sum(1)/266
    assert abs(new[0]-sc[remove][7])<1e-12
    for i,target in enumerate(['ARID1A','PIK3CA']):
        ov=joint['metrics'][:,1,i,1];assert abs(ov[0]-[147,158][i]/266)<1e-12
        exe.append([tag,target,*ci(new-ov)])
    exe.append([tag,'Direct concordance',*ci(new)])
    allres.append(new);record.append(info)
    print(tag,'valid',np.sum(np.isfinite(new[1:])))
tab(POST/'07_事后直接比较.csv',['队列','方案','区间条件','对数','对','平','错','估计','下限','上限','有效轮数'],sc)
tab(POST/'08_相对原任务.csv',['队列','方案','原任务','对数','改对','改错','差值','下限','上限','有效轮数'],diff)
tab(POST/'09_追加对照联合重抽.csv',['方案','原任务或本身','估计或差值','分位下限','分位上限','有效轮数'],exe)
arrays(POST/'10_直接任务重抽.npz',score=np.stack(allres),training_info=np.stack(record))
print(sc,diff[:4],exe)
