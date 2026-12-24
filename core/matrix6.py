"""逐块读取稀疏计数，固定编号与原名双查。汇总全矩阵分母，避免只按目标基因归一。"""
from tissue6 import *
import tarfile
def universe():
    gn=[z['原文符号']for z in ft() if z['主规则118']=='1']
    assert not(set(gn)&set(MARK))
    return gn+MARK
def featureids():
    z=read(T/'逐份逐基因查原件.csv')
    allid=defaultdict(set)
    for v in z:allid[v['固定名']].add(v['固定编号'].split('.')[0])
    assert all(len(allid[k])==1 for k in universe())
    return {k:next(iter(allid[k])) for k in universe()}
def select(feat,missing=()):
    idlist=[r[0].split('.')[0]for r in feat];symlist=[r[1]for r in feat]
    owned=featureids();idx=[];names=[]
    for g in universe():
        u=owned[g]
        if g in missing:
            assert u not in idlist and g not in symlist
            continue
        assert symlist.count(g)==idlist.count(u)==1 and idlist.index(u)==symlist.index(g),g
        names.append(g);idx.append(idlist.index(u))
    return names,idx
def mtx(feat,stream,require=True):
    nm,idx=select(feat,require if isinstance(require,tuple)else ()) if require else ([],[])
    with gzip.GzipFile(fileobj=stream)as reader:
        line=reader.readline()
        while line.startswith(b'%'):line=reader.readline()
        nf,n,k=map(int,line.split());assert nf==len(feat) and 1<=n<=100000
        lookup=np.full(nf+1,-1,dtype=np.int32);lookup[np.array(idx,dtype=int)+1]=np.arange(len(idx))
        mit=np.array([False]+[str(r[1]).upper().startswith('MT-')for r in feat])
        x=np.zeros((n,len(idx)),dtype=np.int64)
        tot=np.zeros(n,dtype=np.int64);ng=tot.copy();mt=tot.copy();last=-1;rem=b'';total=0
        while True:
            b=reader.read(3*1024*1024)
            if not b and not rem.strip():break
            r,_,rem=(rem+(b or b'\n')).rpartition(b'\n')
            t=np.fromstring(r,dtype=np.int64,sep=' ').reshape(-1,3)
            if not len(t):continue
            a,h,v=t.T;h=h-1
            assert h[0]>=last and np.all(h[1:]>=h[:-1])and h[-1]<n and a.min()>0 and a.max()<=nf and v.min()>0
            last=h[-1]
            m=np.r_[0,np.flatnonzero(h[1:]!=h[:-1])+1];ids=h[m]
            tot[ids]+=np.add.reduceat(v,m);ng[ids]+=np.diff(np.r_[m,len(v)])
            mt[ids]+=np.add.reduceat(v*mit[a],m)
            if idx:
                s=lookup[a];q=s>=0;assert not np.any(x[h[q],s[q]])
                x[h[q],s[q]]=v[q]
            total+=len(t)
        assert total==k and k==ng.sum() and np.min(tot)>=0 and np.all(tot>=ng)and np.all(x.sum(1)<=tot)
    return nm,x,tot,ng,mt
def drop(p):
    nm=universe();seen=set()
    with gzip.open(p,'rt',encoding='utf-8-sig')as f:
        header=next(f);n=header.count(',')
        tot=np.zeros(n,dtype=np.int64);ng=tot.copy();mt=tot.copy();x=np.zeros((n,len(nm)),dtype=np.int64);cnt=0
        for s in f:
            sym,line=s.rsplit('",',1)
            name=sym.lstrip('"');v=np.fromstring(line,dtype=np.int64,sep=',')
            assert len(v)==n and np.min(v)>=0
            tot+=v;ng+=v>0
            if name.upper().startswith('MT-'):mt+=v
            if name in nm:
                assert name not in seen;seen.add(name);x[:,nm.index(name)]=v
            cnt+=1
        assert seen==set(nm)and cnt==37226 and np.all(tot>=ng)
    return nm,x,tot,ng,mt
