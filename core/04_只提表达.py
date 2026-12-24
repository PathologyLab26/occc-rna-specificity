"""准备阶段只从 DNA 表读取第一列键。不传递病例编号、临床、标签或其他协变量至预测程序。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
check(DEV/'08_模型封存.json')
b=openpyxl.load_workbook(source(2,'MOESM2'),read_only=True,data_only=True)
try:keys=[r[0]for r in b['mutation spectrum'].iter_rows(min_col=1,max_col=1,values_only=True)]
finally:b.close()
assert keys[0]=='OCCC case' and len(keys)==102 and keys[-1]is None
keys=keys[1:-1];assert len(set(keys))==100 and all(type(u)==int for u in keys)
rna=xls(source(2,'MOESM3'),'Raw RPKM data')
other=xls(source(2,'MOESM3'),'Norm. expression of selected')[0][2:]
cols=[re.fullmatch(r'(\d{3}) - RPKM',str(v))[1]for v in rna[0][1:]]
ids=list(map(int,cols));k=sorted(set(ids)&set(keys))
assert len(k)==92 and len(set(keys)|set(ids))==113 and len(set(map(str,keys))&set(cols))==21
assert set(other)==set(ids)and len(other)==len(set(ids))==len(ids)==105
ft0=ft();nm=[r['原文符号']for r in ft0]
d={str(s[0]).strip():s[1:]for s in rna[1:]};assert len(d)==len(rna)-1==171
r=np.array([d[g]for g in nm],float).T;assert np.isfinite(r).all()
x=r[[ids.index(u)for u in k]];assert x.shape==(92,141)
with gzip.open(source(4,'RNA_count'),'rt',encoding='utf-8-sig')as f:
    it=csv.reader(f,delimiter='\t');ch=next(it)[1:]
    dc={};total=np.zeros(len(ch),np.int64);cnt=0
    for row in it:
        a=np.array(row[1:],np.int64)
        assert (a>=0).all()and len(a)==len(ch)
        total+=a;cnt+=1
        if row[0]in nm or row[0]=='MRE11A':
            assert row[0]not in dc;dc[row[0]]=a
assert cnt==20242 and len(set(ch))==len(ch)==43 and (total>0).all()and 'MRE11' not in dc and 'MRE11A'in dc
dc['MRE11']=dc.pop('MRE11A')
idx=sorted([i for i,g in enumerate(ch)if g.startswith('Pre_Acc')],key=lambda i:int(ch[i].split('Acc')[1]))
assert len(idx)==29 and len({int(ch[i].split('Acc')[1])for i in idx})==29
pre=[int(ch[i].split('Acc')[1])for i in idx]
intmat=np.array([dc[g][idx]for g in nm],np.int64).T
x2=(intmat*1e6)/total[idx,None]
assert x2.shape==(29,141)and np.isfinite(x2).all()
ii,jj=pairidx(len(pre))
assert np.array_equal(np.sign(x2[ii]-x2[jj]),np.sign(intmat[ii]*total[idx][jj,None]-intmat[jj]*total[idx][ii,None]))
def h(l):return hashlib.sha256(','.join(map(str,l)).encode()).hexdigest()
arrays(IN/'09_匿名外部RNA.npz',s92=x,r29=x2,nm=nm)
savej(IN/'10_连接顺序摘要.json',dict(主外部=dict(逐字匹配=21,DNA=len(keys),RNA=len(ids),双测=len(k),ID顺序SHA=h(k)),复发=dict(全基因行=cnt,Pre=29,On=14,别名='MRE11A -> MRE11',ID顺序SHA=h(pre))))
trows=[]
for name,mat in [('Bolton',load(IN/'06_仅开发.npz')['x']),('Struzinska',x),('DaiPre',x2)]:
    i,j=pairidx(len(mat))
    print(name,mat.shape,'常数项',sum(np.ptp(mat,axis=0)==0))
    for ind,g in enumerate(nm):
        z=mat[:,ind]
        trows.append([name,g,ft0[ind]['主规则118'],len(z),int(sum(~np.isfinite(z))),int(sum(z==0)),len(np.unique(z)),int(np.ptp(z)==0),len(i),int(sum(z[i]==z[j])),float(np.mean(z[i]==z[j]))])
tab(IN/'11_表达分辨力.csv',['平台','基因','主规则','人数','缺失','实测零','唯一值','恒定','全无序对数','等值对数','等值比例'],trows)
seal(IN/'12_表达指纹.json',[J/'04_只提表达.py',*[p for p in IN.glob('*')if p.name[:2]in('09','10','11')]],'仅生成匿名表达、顺序摘要和测量质控。')
