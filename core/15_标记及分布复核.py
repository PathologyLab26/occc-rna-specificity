import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from matrix6 import *
# 原筛选标记和独立标记的尺度核查
def rows(j):
    d=xls(source(14,'.xlsx'),'Table S'+str(j))
    p=next(k for k,r in enumerate(d)if str(r[0]).strip()=='Sample')
    return [dict(zip([str(x).strip()for x in d[p]],r))for r in d[p+1:] if r[0]]
a,b=rows(1),rows(2)
key=lambda y:str(y).strip()
use=lambda x:key(x['Histotype']).upper()in('CCOC','CCC','OCCC')
meth={key(r['Sample']):r for r in a if use(r)}
l='Matched methylation sample'
f1=Counter(key(r['Sample'])for r in a);f2=Counter(key(r['Sample'])for r in b);f3=Counter(key(r[l])for r in b)
links=[(t,meth[key(t[l])])for t in b if use(t)and t.get(l)and key(t[l])in meth and f1[key(t[l])]==f3[key(t[l])]==f2[key(t['Sample'])]==1]
ok=[(t,s)for t,s in links if t['KEEP']==s['KEEP']=='Yes']
subset=np.array([not bool(t.get('Note')or s.get('Note'))for t,s in ok])
assert [len(meth),sum(use(r)for r in b),len(links),len(ok),sum(subset)]==[48,28,26,21,20]
req=featureids();x={}
with gzip.open(source(14,'log2rpkm'),'rt',encoding='utf-8-sig')as f:
    q=csv.reader(f,delimiter='\t');head=next(q)
    cols=[head.index(key(r['Sample']))for r,s in ok]
    assert len(cols)==len(set(cols))==21
    for row in q:
        g=row[1]
        if g in MARK and row[0].split('.')[0]==req[g]:
            assert g not in x
            x[g]=[float(row[c])for c in cols]
assert set(x)==set(MARK)-{'PECAM1'}
xe=np.array([x[g]for g in EP]).mean(0);xf=np.array([x[g]for g in FB]).mean(0)
z=xe-xf;st=np.array([s['Stroma Estimate']for t,s in ok],float);le=np.array([s['Leukocyte Estimate']for t,s in ok],float)
assert np.all(np.isfinite(np.array([*x.values(),st,le])))
out=[];rm=[]
for t,ix in [('主20',np.flatnonzero(subset)),('两表保留21',np.arange(len(ok)))]:
    for name,xv,yv in [('Z与间质',z,st),('Z与白细胞',z,le),('Z与VWF',z,x['VWF']),('F与间质',xf,st),('VWF与间质',x['VWF'],st)]:
        x1=np.array(xv);y1=np.array(yv)
        d=[]
        for j in ix:
            ids=ix[ix!=j];v=rho(x1[ids],y1[ids]);d.append(v);rm.append([t,name,'V%02d'%(j+1),v])
        out.append([t,name,len(ix),rho(x1[ix],y1[ix]),min(d),max(d)])
tab(RG/'14_温哥华标记.csv',['代号','主20','上皮标记','纤维标记','Z','间质估计','白细胞估计','VWF'],[['V%02d'%(j+1),int(v),xe[j],xf[j],z[j],st[j],le[j],x['VWF'][j]]for j,v in enumerate(subset)])
tab(RG/'15_温哥华相关.csv',['口径','对照','标本数','Spearman','删一最小','删一最大'],out)
tab(RG/'16_温哥华逐份剔除.csv',['口径','对照','移除','Spearman'],rm)
print('标记',[(s,k,round(r,3))for s,k,n,r,a,b in out[:5]])
# 重新用开发筛选及变异长表按条目和病例计数，和大纲前核验比对。
c={'__file__':str(J/'01_开发输入.py')};code=(J/'01_开发输入.py').read_text('utf8').split('def report(blk):')[0]
exec(compile(code,c['__file__'],'exec'),c)
keep,ln,grp,key=[c[h]for h in ['keep','ln','grp','key']]
vout=[];kout=[]
for k,g in enumerate(TARGET):
    vc=({'Frameshift indel','Nonsense'}if not k else{'Missense'})
    for h,sub in [('全部有该基因记录',lambda x:x[k]=='1'),('仅该基因有记录',lambda x:x[k]=='1'and x[1-k]=='0'),('两个基因均有记录',lambda x:x=='11')]:
        ids={key(r)for r in keep if sub(grp(r))}
        case=[t for t in ln if t['gene']==g and key(t)in ids]
        ct=Counter(t['variant_class']for t in case)
        n=len({key(r)for r in case if r['variant_class']in vc})
        vout.append([g,h,len(ids),n,len(case),sum(ct[t]for t in vc),*[ct[t]for t in ('Frameshift indel','Nonsense','Missense','Splice or other','Inframe indel')]])
        for u,cnt in sorted(ct.items()):
            kout.append([g,h,u,len(ids),len({key(r)for r in case if r['variant_class']==u}),len(case),cnt])
tab(IN/'13_开发变异条目与人数.csv',['基因', '人群', '有记录人数', '指定类型至少一次人数', '记录数', '指定类型记录数', '移码插缺条目', '无义条目', '错义条目', '剪接或其他条目', '框内插缺条目'],vout)
tab(IN/'14_各类型逐项人数.csv',['目标','人群','类型','总人数','至少一条该类型人数','全部条目','该类条目'],kout)
print('开发变异',[(z[0],z[2:6])for z in vout[::3]])
