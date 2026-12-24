"""固定标记、非参数秩、分区与表达核验的公用函数。"""
from core6 import *
EP='EPCAM PAX8 KRT7 KRT8'.split()
FB='COL1A1 COL1A2 COL3A1 DCN'.split()
HE='KRT18 MUC1'.split()
HF='LUM COL6A1'.split()
IM='PTPRC CD3D CD68'.split()
EN='PECAM1 VWF'.split()
MARK=EP+FB+HE+HF+IM+EN
def locked():
    check(DEV/'08_模型封存.json')
    M=load(DEV/'05_开发规则.npz');g=M['nm'][M['main']].tolist()
    w=M['w'][0][:,M['main']];assert w.shape==(2,118)
    return g,w
def rank(x):
    x=np.asarray(x);i=np.argsort(x,kind='stable');k=np.flatnonzero(np.r_[True,x[i][1:]!=x[i][:-1],True])
    v=np.empty(len(x));v[i]=np.repeat((k[1:]+k[:-1]+1)/2,k[1:]-k[:-1])
    return v
def rho(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if not(len(x)>1 and np.isfinite(x).all()and np.isfinite(y).all() and np.ptp(x)>0 and np.ptp(y)>0):return np.nan
    a=rank(x);b=rank(y);a-=a.mean();b-=b.mean()
    return float(a@b/(np.linalg.norm(a)*np.linalg.norm(b)))
def bind(x,nm,ls):return x[..., [nm.index(a) for a in ls]]
def mark(x,nm,logs=True,miss=False):
    def f(ls):
        if not set(ls)<=set(nm):
            if miss:return np.full(x.shape[:-1],np.nan)
            raise KeyError(str(set(ls)-set(nm)))
        s=bind(x,nm,ls)
        return (np.log1p(s)if logs else s).mean(-1)
    a,b,c,d,i,e=[f(l)for l in [EP,FB,HE,HF,IM,EN]]
    return np.stack([a-b,a,b,c,d,i,e],axis=-1)
labels=['Z','E','F','留E','留F','免疫','内皮']
def blocksig(a):return np.linalg.norm(a,axis=-1)
