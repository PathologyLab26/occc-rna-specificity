"""方向岭回归。每个训练块只含一个来源内部的表达差。"""
from core6 import *
def blocks(data,mask,col):
    out={}
    for st in sorted(set(data['s'][mask])):
        sel=np.where(mask&(data['s']==st))[0]
        x=data['x'][sel][:,col].astype(np.float64)
        mat=np.sign(x[:,None,:]-x[None,:,:])
        out[st]=(mat,data['y'][sel],sel)
    return out
def suff(D,y,t,method='normal',rng=None):
    a=y[:,t];h=y[:,1-t].copy()
    m=int(a.sum());n=len(a)-m
    if m*n==0:return None
    if method=='random':
        for b in [0,1]:h[a==b]=rng.permutation(h[a==b])
    elif method not in ('normal','fixed'):raise ValueError(method)
    sets=[(a==1,a==0)]if method=='normal'else[((a==1)&(h==v),(a==0)&(h==v))for v in(0,1)]
    Z=np.zeros((D.shape[2],)*2);v=np.zeros(len(Z));k=0
    for i,j in sets:
        x=D[np.ix_(i,j)].reshape(-1,len(Z));assert len(x)>0
        k+=len(x);Z+=(x.T@x)/(len(x)*len(sets));v+=x.mean(0)/len(sets)
    return Z,v,m*n/(m+n),m,n,k
def beta(st,d,l=1.,eq=False,hold=None):
    # 按列出的训练来源重新相加，不从总和相减留出来源。
    ks=[k for k,r in st.items()if k!=hold and r is not None]
    assert ks and hold not in ks
    w=np.array([1 if eq else st[k][2] for k in ks],float);w/=w.sum()
    H=np.eye(d)*l;b=np.zeros(d)
    for k,t in zip(ks,w):
        H+=t*st[k][0];b+=t*st[k][1]
    u=np.linalg.solve(H,b)
    assert np.isfinite(u).all() and np.max(abs(H@u-b))<1e-10
    return u,[(k,*st[k][3:],r)for k,r in zip(ks,w)]
def fit(bs,t,method='normal',rng=None,l=1.,eq=False,fold=False,perm=None):
    st={};valid={};d=next(iter(bs.values()))[0].shape[2]
    for k,(D,yy,ix)in bs.items():
        y=yy if perm is None else yy[perm[k]]
        st[k]=suff(D,y,t,method,rng)
        valid[k]=y
    if not fold:return beta(st,d,l,eq)
    out=[];co=[]
    for k,(D,yy,ix)in bs.items():
        b,ww=beta(st,d,l,eq,k);co.append(b)
        assert k not in [r[0]for r in ww]
        assert not np.intersect1d(ix,np.concatenate([bs[r[0]][2]for r in ww])).size
        y=valid[k]
        g=y[:,0]+2*y[:,1];a=y[:,t]
        dec=vote((D.reshape(-1,d)@b).reshape(D.shape[:2]))
        assert (dec==-dec.T).all()
        line=[]
        for i,j in rulegrp(t)+[(None,None)]:
            z=dec[np.ix_(g==i,g==j)]if i is not None else dec[np.ix_(a==1,a==0)]
            n=z.size;win=int(np.sum(z>0));tie=int(np.sum(z==0))
            line.append((n,win,tie,n-win-tie,(win+tie/2)/n if n else np.nan))
        assert line[4][0]==sum(q[0]for q in line[:4])
        out.append(line)
    return np.array(out),np.array(co)
def calc(b,how='normal',perm=None):
    z=[fit(b,t,how,fold=True,perm=perm)for t in [0,1]]
    cnt=np.array([u[0]for u in z]);a=cnt[:,:,:,4]
    return cnt,np.concatenate([a,a[:,:,:2].mean(2,keepdims=True)],axis=2),np.array([u[1]for u in z])
def mean_s(x,axis=1):
    n=np.isfinite(x).sum(axis=axis)
    return np.nansum(x,axis=axis)/np.where(n>0,n,np.nan)
