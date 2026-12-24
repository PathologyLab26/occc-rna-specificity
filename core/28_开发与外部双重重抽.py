"""事后。原开发来源内抽整人，重新拟合固定的118项模型。外部固定或原重抽同一行，绝不挑模型。"""
import sys,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
from ridge6 import blocks,beta,suff
q,b=inputs();g=q['g'];W=load(DEV/'05_开发规则.npz');data=load(IN/'06_仅开发.npz')
main=W['main'];x=load(IN/'09_匿名外部RNA.npz');assert np.array_equal(data['nm'],x['nm'])and np.array_equal(W['nm'],data['nm'])
assert main.sum()==118 and W['names'][0]=='main'
ref=preds()[0][0]
B=boot0(b);n=len(B);assert n==10001
rng=np.random.default_rng(2026122301)
# 整行次数，按来源独立。不在开发重抽中固定各基因状态人数。
R=np.ones((n,len(data['s'])),dtype=np.int16)
for s in sorted(set(data['s'])):
    i=np.where(data['s']==s)[0]
    R[1:,i]=rng.multinomial(len(i),np.full(len(i),1/len(i)),size=n-1)
    assert (R[:,i].sum(1)==len(i)).all()
assert (R.sum(1)==197).all()
y=data['y'];z=data['x'][:,main].astype(float);X0=x['s92'][:,main].astype(float)
train=[];test=[];sources=sorted(set(data['s']))
for t in [0,1]:
    i,j=np.where((data['s'][:,None]==data['s'][None,:])&(y[:,t,None]==1)&(y[None,:,t]==0))
    assert len(i)==[3006,2931][t]
    # 来源权重 m*n/(m+n) 再除以该来源对数 m*n，故每一对的权重为 1/(m+n) 后统一归一。
    ns=Counter(data['s']);w0=np.array([1./ns[s]for s in data['s'][i]])
    train.append((i,j,np.sign(z[i]-z[j]),w0))
    pieces=[]
    for k,(ix,jx)in sets(g,t).items():
        xx,yy=np.meshgrid(ix,jx,indexing='ij');pieces.append((xx.ravel(),yy.ravel()))
    a,c=(np.concatenate(v)for v in zip(*pieces));lim=np.cumsum([0]+[len(i) for i,j in pieces])
    test.append((a,c,np.sign(X0[a]-X0[c]),lim))
def refit(t,k):
    i,j,D,wt=train[t]
    w=R[k,i]*R[k,j]*wt
    mask=w>0;dw=D[mask];ww=w[mask]/w.sum()
    h=dw.T@(ww[:,None]*dw);h.flat[::len(h)+1]+=1
    u=np.linalg.solve(h,ww@dw)
    if k==0:assert np.max(abs(u-W['w'][0,t,main]))<1e-11
    if k in (0,1,18,483,5084,9876):
        temp={}
        for s in sources:
            ids=np.where(data['s']==s)[0];ix=np.repeat(ids,R[k,ids])
            temp[s]=suff(np.sign(z[ix,None,:]-z[None,ix,:]),y[ix],t)
        assert max(abs(u-beta(temp,118)[0]))<1e-10
    return u
names=['S','D','T','T-D']
res=np.zeros((n,2,2,4));joint=np.zeros((n,2));start=time.perf_counter()
for h in range(0,n,80):
    sl=slice(h,min(h+80,n));u0=[]
    for t in range(2):
        a,c,D,lim=test[t];bs=np.stack([refit(t,k)for k in range(sl.start,sl.stop)])
        v=vote(bs@D.T)
        if h==0:assert np.array_equal(v[0],ref[t,a,c])
        wins=(1.+v)/2;mult=B[sl,a]*B[sl,c]
        for j,m in enumerate([np.ones_like(mult),mult]):
            layer=np.stack([(wins[:,i:k]*m[:,i:k]).sum(1)/(k-i)for i,k in zip(lim[:-1],lim[1:])],1)
            T=(wins*m).mean(1)
            res[sl,j,t,:]=np.stack([layer[:,:2].mean(1),layer[:,3],T,T-layer[:,3]],1)
        r=v[:,lim[-2]:];u0.append(r if not t else r.reshape(-1,14,19).transpose(0,2,1).reshape(-1,266))
        if not t:md=mult[:,lim[-2]:]
        else:assert np.array_equal(md,mult[:,lim[-2]:].reshape(-1,14,19).transpose(0,2,1).reshape(-1,266))
    same=(u0[0]*u0[1]==-1);joint[sl,0]=same.mean(1);joint[sl,1]=(same*md).mean(1)
    if h%800==0:print(h,round(time.perf_counter()-start,1),flush=True)
sums=[];rep=load(EV/'10_主外部重抽.npz')
for j,l in enumerate(['仅重抽开发','开发与外部同轮重抽']):
    for t,k in enumerate('AP'):
        for a,y0 in enumerate(names):
            z0=res[:,j,t,a];alpha=.025 if a<2 else .05
            assert abs(z0[0]-rep[k+y0][0])<1e-12 and np.isfinite(z0).all()
            sums.append([l,k,y0,1-alpha,np.median(z0[1:]),*ci(z0,alpha)])
    assert abs(joint[0,j]-181/266)<1e-12
    sums.append([l,'AP','同选一份',.95,np.median(joint[1:,j]),*ci(joint[:,j])])
    print(l,[(r[1],r[2],round(float(r[6]),4),round(float(r[7]),4))for r in sums if r[0]==l])
arrays(QA/'08_开发重抽计数与估计.npz',n=R,metrics=res,same=joint,names=names)
tab(QA/'09_开发重抽分位数.csv',['条件','规则','比较','名义范围','重抽中位数','原估计','分位下限','分位上限','有效轮'],sums)
print('完成',now())
