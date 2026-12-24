"""预测封存后才接入。无训练入口。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
st=check(BL/'00_两队列预测封存.json');check(DEV/'08_模型封存.json');check(IN/'12_表达指纹.json')
print('预测封存',st,'接入',now())
def h(l):return hashlib.sha256(','.join(map(str,l)).encode()).hexdigest()
d=xls(source(2,'MOESM2'),'mutation spectrum');r=xls(source(2,'MOESM3'),'Raw RPKM data')
dd={v[0]:v for v in d[1:-1]}
keys={int(c.split()[0])for c in r[0][1:]};i=sorted(keys&set(dd));summary=js(IN/'10_连接顺序摘要.json')
assert len(dd)==100 and h(i)==summary['主外部']['ID顺序SHA']
val=lambda x,k:dd[x][d[0].index(k)]
has=lambda x,k:val(x,k)is not None and bool(str(val(x,k)).strip())
flag=lambda x:''.join(str(int(has(x,t)))for t in TARGET)
g=np.array([flag(x)for x in i]);out=[flag(x)for x in set(dd)-keys]
pur=np.array([round(val(x,'% TU buněk')*100,8) if type(val(x,'% TU buněk'))in(int,float)else np.nan for x in i])
dep=np.array([val(x,'Average Coverage')for x in i],float)
tp=np.array([has(x,'TP53')for x in i]);ptype=np.array([type(val(x,TARGET[1]))is str for x in i])
assert four(g)==[29,19,14,30]and four(out)==[4,1,1,2]
assert np.isfinite(pur).sum()==89 and np.nanmedian(pur)==65 and np.nanmin(pur)==20 and np.nanmax(pur)==90
assert np.all(np.isfinite(dep))and np.min(dep)>0 and tp.sum()==9 and ptype.sum()==1
assert sum(has(x,'TP53')for x in dd)==12 and d[-1][d[0].index('TP53')]==13
assert not any(type(val(x,TARGET[0]))is str for x in i)
assert four(g[np.isnan(pur)])==[1,1,0,1]
def norm(s):
    if type(s) in (float,int) and s==int(s):return int(s)
    return int(re.fullmatch(r'(?:Acc)?(\d+)',str(s).strip(),re.I)[1])
def times(a):
    rows=[(norm(r[0]),str(r[1]))for r in xls(source(4,'MOESM4'),a)[2:]if r[0]is not None and re.fullmatch(r'(?:Acc)?\d+',str(r[0]),re.I)]
    return set(rows)
bg={};titles=[]
with gzip.open(source(4,'series_matrix'),'rt',encoding='utf-8-sig')as f:
    for line in f:
        if not line.startswith('!Sample_'):continue
        row=next(csv.reader([line],delimiter='\t'))
        if row[0]=='!Sample_title':titles=row[1:]
        if row[0]=='!Sample_characteristics_ch1'and ': 'in row[1]:bg[row[1].split(': ')[0]]=[x.split(': ',1)[1]for x in row[1:]]
geo={(norm(p),t):z for p,t,z in zip(bg['occc sample id'],bg['treatment'],bg['genetic backgrounds'])}
assert len(geo)==43 and geo.keys()==times('Fig. 2c-f')==times('Fig. 2g-h')
with gzip.open(source(4,'RNA_count'),'rt',encoding='utf-8-sig')as f:ct=next(csv.reader(f,delimiter='\t'))[1:]
assert set(ct)=={s.replace('-','_')for s in titles}=={f'{t}_Acc{p}' for p,t in geo}
meta={norm(s[0]):s[1:4]for s in xls(source(4,'MOESM3'),'Survival')[1:]if s[0]is not None}
mut=defaultdict(set)
for q,b,v in xls(source(4,'MOESM3'),'Mutational profile')[1:]:
    if q is not None:mut[norm(q)].add(b)
assert len(mut)==len(meta)==34 and set(mut)==set(meta)
assert sum('PIK3CA'in z for z in mut.values())==18
assert all(meta[p][1:]==(int('PPP2R1AMUT'in z),int('AKTALT'in z))for (p,t),z in geo.items())
pre=sorted(p for p,t in geo if t=='Pre');on=[p for p,t in geo if t=='On']
assert len(pre)==29 and len(on)==14 and set(on)<=set(pre)and h(pre)==summary['复发']['ID顺序SHA']
grp=lambda u:''.join(str(int(t in mut[u]))for t in TARGET)
gre=np.array([grp(u)for u in pre]);rec=np.array([bool(mut[u]-{'NA'})for u in pre])
assert four(gre)==[5,7,3,14]and four(gre[rec])==[3,7,3,14]
print('外部',four(g),'复发',four(gre),four(gre[rec]))
arrays(EV/'01_外部参照.npz',g=g,pur=pur,dep=dep,tp=tp,ptype=ptype,gre=gre,rec=rec)
tab(EV/'02_外部流向.csv',['用途','合计','均无','仅A','仅P','均有'],[[t,len(u),*four(u)]for t,u in [('主外部有DNA',[flag(z)for z in dd]),('其中仅DNA',out),('双测',g),('比例可读',g[np.isfinite(pur)]),('无P文字条目',g[~ptype]),('无TP53条目',g[~tp]),('Dai全表包括NA',[grp(z) for z in meta]),('Dai仅取Pre含NA',gre),('Dai仅取Pre有具体条目',gre[rec])]]+[['主外部仅RNA',13,*([None]*4)],['Dai另有On仅核时点',14,*([None]*4)]])
b=np.zeros((10000,len(g)),np.uint8);rng=np.random.default_rng(BOOT)
for x in GRP:
    loc=np.where(g==x)[0]
    sel=rng.choice(loc,size=(10000,len(loc)),replace=True)
    np.add.at(b,(np.arange(len(b))[:,None],sel),1)
    assert np.all(b[:,loc].sum(1)==len(loc))
assert np.all(b.sum(1)==92)
arrays(EV/'03_10000轮整例次数.npz',b=b)
savej(EV/'04_参照核验.json',{'各轮种子':BOOT,'Dai':{'元数据与两表及表达列匹配':43,'Pre':29,'On':14,'有具体记录Pre':27,'PPP2R1A和AKT吻合':43,'按更正后逐条PIK3CA':18,'ARID1A在Pre与Survival字段差异数':sum(meta[p][0]!=int('ARID1A'in mut[p])for p in pre)},'主外部':{'A文字记录仅在DNA单测':1,'P文字行在双测':1,'TP53逐行':12,'TP53合计格':13,'双测TP53':9,'比例缺失组':four(g[np.isnan(pur)]),'DNA深度最小中位最大':np.quantile(dep,[0,.5,1])}})
seal(EV/'05_计分输入封存.json',[J/'06_接入参照.py',BL/'00_两队列预测封存.json',*EV.glob('0[1-4]_*')],'标签、临床条件与同一份整例重抽矩阵。')
