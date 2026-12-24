"""仅用两端均获作者 RNA 许可标志且与 GEO 相符的编号。逐列全基因分母保留原十进制计数。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tissue6 import *
from decimal import Decimal
f=source(5,'s2_supp');s=xls(f);keys=s[2]
assert keys[0]=='RNA_ID'
rec=[dict(zip(keys,row)) for row in s[3:]if row[0]]
m={r['RNA_ID']:r for r in rec};assert len(m)==len(rec)
s1=xls(source(5,'s1_supp'));assert len(s1)>1 and 'S027' in str(s1)
tit=next(csv.reader([next(v for v in gzip.open(source(5,'series_matrix'),'rt',encoding='utf-8-sig')if v.startswith('!Sample_title'))],delimiter='\t'))[1:]
geo={r.split('_')[-1]:r.split('_')[:2]for r in tit};assert len(geo)==147
all0=sorted(k for k,v in geo.items()if v[0]=='CCOC')
assert len(all0)==40
both=[];ov=[];reasons=[];use=[]
for j in all0:
    if j not in m:continue
    u=m[j]
    assert geo[j]==[u['histotype'],u['cellType']] and u['tumor_id']==j[:-1]
    if u['use_RNA']=='Y':use.append(j)
for k in sorted(set(l[:-1] for l in all0)):
    ee=k+'e';ff=k+'s';ok=ee in use and ff in use
    if ok:
        both.append(k)
        assert m[ee]['anatomic_site']==m[ff]['anatomic_site'] and m[ee]['ARID1A']==m[ff]['ARID1A']
        if m[ee]['anatomic_site']=='Ovary':ov.append(k)
    reasons.append([k,*[m[j]['use_RNA']if j in m else '未列S2'for j in [ee,ff]],int(ok),int(k in ov)])
assert (len(use),len(both),len(ov))==(35,16,13)and 'S027'in both and 'S038s'not in m
assert sum(m[x+'e']['ARID1A']=='present'for x in both)==8
genes,w=locked();need=genes+[x for x in MARK if x not in genes];aliases={'H3-3B':'H3F3B','H3-5':'H3F3C'}
with gzip.open(source(5,'rna_counts'),'rt',encoding='utf-8-sig')as f:
    reader=csv.reader(f,delimiter='\t');cols=next(reader)[1:]
    assert len(cols)==147 and set(cols)==set(geo)
    sel=[cols.index(z+y)+1 for z in both for y in 'es'];tot=[Decimal(0)]*len(sel);dat={};n=0
    for row in reader:
        assert len(row)==148
        dd=[Decimal(row[j])for j in sel];assert min(dd)>=0
        tot=[a+b for a,b in zip(tot,dd)];n+=1
        name=aliases.get(row[0],row[0])
        if name in need:
            assert name not in dat,name
            dat[name]=dd
assert set(need)==set(dat),set(need)-set(dat)
mat=np.array([[float(u/v*10000)for u,v in zip(dat[g],tot)]for g in need]).T.reshape(len(both),2,-1)
assert np.isfinite(mat).all()
e=mat[:,0,:118];f=mat[:,1,:118];sign=mark(mat,need)
print('分区',mat.shape,'基因总数',n,'卵巢',len(ov),'上皮/间质另留方向符合',sum(sign[:,0,3]>sign[:,1,3]),sum(sign[:,0,4]<sign[:,1,4]))
tab(RG/'01_配对流向.csv',['编号','上皮RNA','间质RNA','通过','卵巢子组'],reasons)
tab(RG/'02_另留标记.csv',['编号','部位','分区','全基因总计数',*labels],[[k,m[k+'e']['anatomic_site'],h,str(tot[i*2+j]),*sign[i,j]]for i,k in enumerate(both)for j,h in enumerate(['上皮','间质'])])
tab(RG/'03_配对标记差.csv',['编号','上皮留E减间质留E','间质留F减上皮留F','上皮Z减间质Z'],[[k,sign[i,0,3]-sign[i,1,3],sign[i,1,4]-sign[i,0,4],sign[i,0,0]-sign[i,1,0]]for i,k in enumerate(both)])
arrays(RG/'04_分区归一.npz',E=e,F=f,ids=both,ov=np.isin(both,ov),genes=genes)
savej(RG/'05_分区原值高精度.json',dict(total=list(map(str,tot)),counts=[[str(a)for a in dat[g]]for g in genes],ngenes=n,ordered=both))
