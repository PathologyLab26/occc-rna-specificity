import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from matrix6 import *
records=[];audit=[];pools={};names=universe()
def analyze(dataset,sid,donor,region,vals):
    nm,x,tot,ng,mt=vals
    assert nm==names
    good=(tot>=500)&(ng>=200);n=len(tot)
    m=np.stack([(bind(x,nm,a)>0).sum(1)for a in (EP,FB,IM,EN)],1)
    wide=(m>=2).sum(1)
    pmt=mt*100/np.maximum(1,tot)
    # 高计数仅描述，以样本内常用的上侧箱线图界限标注，保留所有合格条码。
    a,b=np.quantile(tot,[.25,.75]);limit=b+1.5*(b-a)
    audit.append([dataset,donor,sid,region,n,good.sum(),int(np.sum(good&(wide>=2))),int(np.sum(good&(wide==0))),*np.quantile(tot,[0,.5,.99,1]),limit,int(sum(tot>limit)),*np.quantile(pmt,[.5,.95,1]),np.sum(mt),np.sum(tot)])
    for scope in ['base','strict']:
        def label(j):
            exc=np.delete(m,j,axis=1)
            return good&(m[:,j]>=2)&(np.max(exc,axis=1)<(2 if scope=='base'else 1))
        e,f=label(0),label(1)
        assert not np.any(e&f)
        def estimate(mask):
            if not mask.any():return np.full(7,np.nan)
            z=x[mask].sum(0)*10000/tot[mask].sum()
            return mark(z,nm,logs=False)
        se,sf=estimate(e),estimate(f)
        he=se[3]>sf[3];hf=sf[4]>se[4]
        ne,nf=int(e.sum()),int(f.sum())
        elig=bool(ne>=40 and nf>=20 and he and hf)
        internal=bool(elig and ne>=60)
        if scope=='base':
            print(donor,region,n,ne,nf,elig,internal,flush=True)
        which='可比较'if elig else '/'.join(q for q,f0 in [('上皮少于40',ne<40),('成纤维少于20',nf<20),('另留上皮未通过',not he),('另留成纤维未通过',not hf)]if f0)
        records.append([dataset,sid,donor,region,scope,n,int(good.sum()),ne,nf,int(he),int(hf),int(elig),int(internal),which,*se,*sf])
        if elig:
            for tag,b in [('e',e),('f',f)]:
                pools[scope+'_'+sid+'_'+tag]=np.column_stack([x[b,:118],tot[b]])
meta=[v for v in read(T/'原包样本与供者对应.csv')if v['系列']=='GSE224334']
assert len(meta)==10
with tarfile.open(source(6,'RAW.tar'),'r:')as z:
    files=z.getnames()
    for r in sorted(meta,key=lambda r:r['样本']):
        sid=r['样本'];donor=r['来源内编号'].split('_')[-1]
        member=lambda suffix:next(g for g in files if g.startswith(sid+'_')and g.endswith(suffix))
        feat=[v.split('\t')for v in gzip.decompress(z.extractfile(member('features.tsv.gz')).read()).decode().splitlines()]
        vals=mtx(feat,z.extractfile(member('matrix.mtx.gz')))
        analyze('Mori',sid,donor,'单核',vals)
assert sum(t[4]for t in audit)==64749
for r in read(T/'Dropseq原著到公开文件逐份核对.csv'):
    sid=r['登记号'];analyze('Dropseq',sid,r['原著表2标本'].split('-')[0],r['部位'],drop(source(7,sid)))
tab(SC/'01_初筛与质量.csv',['来源','供者','样本','部位','条码','过初筛','多类同时达标','无类达标','最小计数','计数中位','计数P99','最大计数','Q3加1.5IQR','超过人数按条码','线粒体百分比中位','线粒体P95','线粒体最大','MT计数','总计数'],audit)
tab(SC/'02_分组成分与核验.csv',['来源','样本','供者','部位','定义','条码','过初筛','上皮数','成纤维数','另留上皮','另留成纤维','通过','同供者','说明',*['E组_'+k for k in labels],*['F组_'+k for k in labels]],records)
arrays(SC/'03_合格供者汇总输入.npz',**pools)
print('分组通过',Counter((a[0],a[4])for a in records if a[11]))
