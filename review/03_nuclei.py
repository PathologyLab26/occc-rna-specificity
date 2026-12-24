from pathlib import Path
import sys,runpy,math
out1,inputs0,rebuild0,res0,assets=[Path(t).resolve()for t in sys.argv[1:]]
sys.argv=[sys.argv[0],str(inputs0),str(rebuild0),str(out1)]
cfg=runpy.run_path(str(Path(__file__).resolve().parents[1]/'context/01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
import gzip,tarfile
EP='EPCAM PAX8 KRT7 KRT8'.split()
FB='COL1A1 COL1A2 COL3A1 DCN'.split()
HE='KRT18 MUC1'.split()
HF='LUM COL6A1'.split()
IM='PTPRC CD3D CD68'.split()
EN='PECAM1 VWF'.split()
MARK=EP+FB+HE+HF+IM+EN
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

ap=['ARID1A','PIK3CA','PTEN','PIK3R1']
owned={a['固定名']:a['固定编号'].split('.')[0]for a in rows(assets/'逐份逐基因查原件.csv')}
owned.update(dict(zip(ap,['ENSG00000117713','ENSG00000121879','ENSG00000171862','ENSG00000145675'])))
def select(feat,missing=()):
    idlist=[r[0].split('.')[0]for r in feat];symlist=[r[1]for r in feat]
    names=ap+MARK;idx=[]
    for g in names:
        u=owned[g]
        assert symlist.count(g)==idlist.count(u)==1 and idlist.index(u)==symlist.index(g),g
        idx.append(idlist.index(u))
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

prior={(r['样本'],r['定义']):r for r in rows(X/'07_单核与单细胞/02_分组成分与核验.csv')if r['来源']=='Mori'}
meta=[v for v in rows(assets/'原包样本与供者对应.csv')if v['系列']=='GSE224334']
assert len(meta)==10
totalNU=0;out=[];hist=[]
with tarfile.open(E/'06_Mori_snRNA/GSE224334_RAW.tar','r:')as z:
    files=z.getnames()
    for r in sorted(meta,key=lambda r:r['样本']):
        sid=r['样本'];donor=r['来源内编号'].split('_')[-1]
        member=lambda suffix:next(g for g in files if g.startswith(sid+'_')and g.endswith(suffix))
        feat=[v.split('\t')for v in gzip.decompress(z.extractfile(member('features.tsv.gz')).read()).decode().splitlines()]
        nm,x,tot,ng,mt=mtx(feat,z.extractfile(member('matrix.mtx.gz')))
        good=(tot>=500)&(ng>=200);totalNU+=len(tot)
        m=np.stack([(bind(x,nm,a)>0).sum(1)for a in (EP,FB,IM,EN)],1)
        for scope in ['base','strict']:
            def pick(j):
                return good&(m[:,j]>=2)&(np.max(np.delete(m,j,axis=1),axis=1)<(2 if scope=='base'else 1))
            e,f=pick(0),pick(1)
            assert not np.any(e&f)
            def estimate(mask):
                if not mask.any():return np.full(7,np.nan)
                zz=x[mask].sum(0)*10000/tot[mask].sum()
                return mark(zz,nm,logs=False)
            se,sf=estimate(e),estimate(f)
            active=(e.sum()>=40 and f.sum()>=20 and se[3]>sf[3] and sf[4]>se[4])
            prev=prior[sid,scope]
            assert [int(sum(e)),int(sum(f)),int(active)]==[int(prev[k])for k in ['上皮数','成纤维数','通过']]
            for group,mask in [('epithelial-like',e),('fibroblast-like',f)]:
                if not mask.any():continue
                d=tot[mask];bins=np.floor(np.log2(d)*2).astype(int)
                h=x[mask,:4]>0;u,v=h[:,:2].T;cnt=int((u&v).sum());ex=float(v.sum()*u.mean())
                cond=0
                for j in np.unique(bins):
                    k=(bins==j)
                    expj=float(u[k].sum()*v[k].mean());cond+=expj
                    hist.append([scope,sid,group,int(j),int(sum(k)),int(sum(u[k])),int(sum(v[k])),int((u[k]&v[k]).sum()),expj])
                out.append([scope,sid,group,int(active),len(u),np.median(d),*h.sum(axis=0),cnt,ex,cond,cnt/len(u),cond/len(u),(cnt-cond)/len(u)])
        print(sid,len(tot),flush=True)
assert totalNU==64749
assert sum(r[3]for r in out if r[0]=='base'and r[2]=='epithelial-like')==6
table('09_nuclear.csv','gate sample compartment eligible nuclei median_UMI A_rna P_rna PTEN_rna PIK3R1_rna AP_observed AP_independent AP_depth_ref AP_fraction AP_ref_fraction excess'.split(),out)
table('10_nuclear_depth.csv','gate sample compartment depth_bin nuclei A_rna P_rna AP_observed AP_depth_ref'.split(),hist)
