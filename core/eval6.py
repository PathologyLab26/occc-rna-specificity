"""仅从预测封存取方向，再按目标重排计分。0行实测，1…10000行重抽。"""
from core6 import *
def inputs():
    check(EV/'05_计分输入封存.json');check(BL/'00_两队列预测封存.json')
    return load(EV/'01_外部参照.npz'),load(EV/'03_10000轮整例次数.npz')['b'].astype(float)
def preds(k='s92'):
    z=load(BL/(k+'_all.npz'));n=int(max(z['j']))+1
    v=z['v'];a=np.zeros((len(v),2,n,n),np.int8)
    a[:,:,z['i'],z['j']]=v;a[:,:,z['j'],z['i']]=-v
    return a,z['names'].tolist()
def div(num,den):
    return np.divide(num,den,out=np.full_like(np.asarray(num,float),np.nan),where=np.asarray(den)>0)
def ci(v,alpha=.05):
    a=v[1:];a=a[np.isfinite(a)]
    if len(a)==0:return [v[0],None,None,0]
    return [v[0],*np.quantile(a,[alpha/2,1-alpha/2]),len(a)]
def boot0(b):return np.vstack([np.ones(b.shape[1]),b])
def subscore(q,i,j,z,b):
    # z 的 i、j 为全局编号。两端在同一重抽中的整人出现次数相乘。
    m=np.ix_(i,j);ok=z[m]
    a=b[:,i];c=b[:,j]
    mat=q[m]
    den=((a@ok)*c).sum(1)
    num=((a@(mat*ok))*c).sum(1)
    return num,den
def sets(g,t):
    sel=[np.flatnonzero(g==s)for s in GRP]
    return {k:(sel[a],sel[b])for k,(a,b)in zip(['C0','C1','B','D'],rulegrp(t))}
def run(u,g,t,b,keep=None,mask=None,swap=True):
    n=len(g)
    if keep is None:keep=np.ones(n,bool)
    z=keep[:,None]&keep[None,:]
    if mask is not None:z&=mask
    assert np.array_equal(z,z.T)
    out={};pars=[];nn={};ww={}
    for h,(i,j)in sets(g,t).items():
        m=np.ix_(i,j);v=u[t][m];sel=z[m]
        p=sel.sum(1);q=sel.sum(0);N=sel.sum()
        w,l,d=[int(np.sum((v==a)&sel))for a in(1,0,-1)]
        assert w+l+d==N
        pars.append([h,np.count_nonzero(p),np.count_nonzero(q),N,w,l,d,(w+.5*l)/N if N else None,max(p,default=0),max(q,default=0),max(max(p,default=0),max(q,default=0))/N if N else None])
        ww[h],nn[h]=subscore((u[t]+1.)/2,i,j,z,b)
        out[h]=div(ww[h],nn[h])
        if swap and h in ('C0','C1'):
            sw,_=subscore((u[1-t]+1.)/2,i,j,z,b)
            out['X'+h[-1]]=div(sw,nn[h])
    out['S']=(out['C0']+out['C1'])/2
    out['Sw']=div(ww['C0']+ww['C1'],nn['C0']+nn['C1'])
    out['T']=div(sum(ww.values()),sum(nn.values()))
    out['T-D']=out['T']-out['D'];out['S-D']=out['S']-out['D']
    if swap:
        out['X']=(out['X0']+out['X1'])/2
        out['S-X']=out['S']-out['X'];out['S-(1-X)']=out['S']+out['X']-1
    return out,pars
def direct(u,g):
    ix=np.where(g=='10')[0];jx=np.where(g=='01')[0]
    return ix,jx,u[0][np.ix_(ix,jx)],-u[1][np.ix_(ix,jx)]
def nine(u,g,b):
    i,j,a,p=direct(u,g);c=[]
    for k in (1,0,-1):
        for h in (1,0,-1):
            r=((a==k)&(p==h))
            c.append(int(r.sum()))
    assert sum(c)==a.size
    res=[]
    for r in [(a==1)&(p==1),(a==-1)&(p==-1),(a*p==-1),(a*p==0)]:
        res.append(div(((b[:,i]@r)*b[:,j]).sum(1),b[:,i].sum(1)*b[:,j].sum(1)))
    assert np.allclose(sum(res),1)
    return c,res
def loo(u,g,prefix):
    i,j,a,p=direct(u,g);r=[]
    for x in np.r_[i,j]:
        ok=(i!=x)[:,None]&(j!=x)[None,:]
        dd=[np.mean((v[ok]+1)/2)for v in (a,p)]
        r.append([prefix+str(x+1).zfill(3),'g'+g[x],ok.sum(),*dd,min(dd),np.mean(((a==1)&(p==1))[ok])])
    return r
