"""按 V6 重建开发集。只使用 Bolton、外部已确定的特征清单及其历史来源合计数。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
def get(s):return read(source(1,s),',' if s.endswith('.csv') else '\t','latin1')
def keyed(L,k):
    m=defaultdict(list)
    for r in L:m[r[k]].append(r)
    return m
def blank(x):return str(x).lower().strip()in{'na','na.','n/a','','none','missing','unknown','8888','9999'}
fs=ft()
genes=[r['GENCODE版本号']for r in fs]
raw,rec=rscript(J/'01_read.R',[source(1,'.rds')],('\n'.join(genes)+'\n').encode())
print(rec)
mat=[l.split('\t')for l in raw.decode().splitlines()]
cols=mat[0];assert len(cols)==len(set(cols))==200 and [r[0]for r in mat[1:]]==genes
mat=np.array([r[1:]for r in mat[1:]],float)
assert mat.shape==(141,200)and np.isfinite(mat).all()
cc=keyed(get('clinical_fin_minimum.txt'),'leukgen_sample_id')
w=get('masterdf_wide_minimum.txt')
m=keyed(get('idMapping_RNA_clinical.csv'),'leukgen_sample_id')
k=keyed(get('RNA.clusters.minimum.txt'),'mergeid')
assert len(k)==len(m)==200 and all(len(t)==1 for t in [*m.values(),*k.values()])
assert set(cols)=={r[0]['rnaId'] for r in m.values()}
key=lambda r:r['TARGET_NAME']
flow=[('宽表全部行',len(w))]
w=[r for r in w if not blank(r['site'])];flow.append(('来源明确',len(w)))
assert all(len(cc[key(r)])==1 for r in w)
cl=lambda r:cc[key(r)][0]
pid=lambda r:cl(r)['leukgen_individualid']
grp=lambda r:''.join(r[t]for t in TARGET)
freq=Counter(pid(r)for r in w)
def matched(r):
    return key(r) in m and m[key(r)][0]['rnaId']in cols and r['has_rna']=='1'and r['mergeid']in k
naive=[r for r in w if key(r) in m and m[key(r)][0]['rnaId']in cols]
nflags=sum(matched(r)for r in w)
assert nflags==198
w=[r for r in w if cl(r)['tumour_type_bin']=='primary'];flow.append(('原发病程',len(w)))
w=[r for r in w if not blank(pid(r)) and freq[pid(r)]==1];flow.append(('依421行核个体号非空且唯一',len(w)))
w=[r for r in w if r['has_leukgen_data']=='TRUE' and all(r[t]in{'0','1'}for t in TARGET)]
flow.append(('两项DNA可读',len(w)))
keep=sorted([r for r in w if matched(r)],key=lambda r:(r['site'],key(r)))
flow.append(('RNA标志、矩阵列、标本表与分组表可核',len(keep)))
assert [n for s,n in flow]==[437,421,416,413,412,197]
assert len(keep)==len(set(map(pid,keep)))==len(set(map(key,keep)))==len({m[key(r)][0]['rnaId']for r in keep})
extra=[r for r in naive if r not in keep]
assert len(naive)==199 and len(extra)==2 and all(grp(r)=='00'for r in extra)
assert sum(blank(pid(r))for r in extra)==sum(not blank(pid(r))and freq[pid(r)]>1 for r in extra)==1
ln=get('masterdf.som.onco.minimum.txt')
for g in TARGET:
    assert {key(r)for r in keep if r[g]=='1'}=={key(r)for r in ln if r['gene']==g}&set(map(key,keep))
def pelvic(r):return 'pelvic' in cl(r)['tumour_type']
def dist(r):return 'distant' in cl(r)['tumour_type']
def pre(r):return cl(r)['pre_tx']=='not pretreated'
def report(blk):
    ages=[float(cl(r)['refage'])for r in blk if not blank(cl(r)['refage'])]
    stage=Counter(cl(r)['stage_binary']for r in blk)
    return [len(blk),*four(list(map(grp,blk))),len(blk)-len(ages),*(np.quantile(ages,[.25,.5,.75]) if ages else ['']*3),stage['I/II'],stage['III/IV'],len(blk)-stage['I/II']-stage['III/IV'],sum(map(pelvic,blk)),sum(map(dist,blk)),len(blk)-sum(map(dist,blk))-sum(map(pelvic,blk)),sum(map(pre,blk)),sum(cl(r)['pre_tx']=='pretreated'for r in blk),sum(pre(r)and not dist(r)for r in blk)]
src=sorted(set(r['site']for r in w));po=[];part=[]
for s in src+['合计']:
    within=lambda data:[r for r in data if r['site']==s or s=='合计']
    d0=within(w);d1=within(keep)
    for z,blk in [('DNA',d0),('DNA+RNA',d1)]:po.append([s,z,*report(blk)])
    for g in GRP:
        a,b=[sum(grp(r)==g for r in u)for u in (d0,d1)]
        part.append([s,'g'+g,a,b,b/a if a else None])
assert report(keep)[1:5]==[71,45,27,54]
assert report(keep)[-6:]==[43,20,134,190,0,171]
assert report(w)[2:4]==[82,66]
print('流程',flow,'四组及病例条件',report(keep))
tab(IN/'02_开发筛选.csv',['步骤','保留数','此步排除数'],[[s,n,None if i==0 else flow[i-1][1]-n]for i,(s,n)in enumerate(flow)])
tab(IN/'03_来源患者特征.csv',['来源','集合','例数','均无','仅A','仅P','均有','年龄缺失','年龄Q25','年龄中位','年龄Q75','I或II','III或IV','分期不明','盆腔','远处','部位不明','未预治','预治','未预治且非明确远处'],po)
tab(IN/'04_RNA纳入构成.csv',['来源','组','DNA例数','配到RNA人数','比例'],part)
tab(IN/'05_固定输入.csv',list(fs[0]),[list(r.values())for r in fs])
obs=mat[:,[cols.index(m[key(r)][0]['rnaId'])for r in keep]].T.copy()
arrays(IN/'06_仅开发.npz',s=[r['site']for r in keep],y=[[int(r[t])for t in TARGET]for r in keep],x=obs,un=[int(pre(r))for r in keep],nod=[int(not dist(r))for r in keep],nm=[r['原文符号']for r in fs])
savej(IN/'07_开发稽核.json',dict(R=rec,数据源='Bolton 48ad01ef0304362b53eb7baa9974d233d09a0197',顺序='来源、公开表TARGET_NAME升序。患者号不写入分析集',原始可接RNA=199,未核患者身份时同时满足标志和分组表=nflags,个体号空且组00=1,个体号重复且组00=1,开发独立数=197,宽长表不符=[0,0],四组=report(keep)[1:5],特征数=obs.shape[1],最小值=obs.min(),最大值=obs.max()))
seal(IN/'08_开发输入指纹.json',[J/'core6.py',J/'01_开发输入.py',J/'01_read.R',PRO,*[p for p in IN.glob('0[2-7]_*')]],'开发仅用Bolton，特征来自原方案固定名单。')
