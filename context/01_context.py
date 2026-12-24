"""Align the four published gene records with the original locked prediction files.
Call with the original input directory, reconstructed output directory, new output directory.
The original outcome definitions and case order must agree before further calculation."""
from pathlib import Path
import os,sys,io,json,re,csv,hashlib,zipfile
from collections import Counter,defaultdict
for setting in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[setting]='1'
import numpy as np
from openpyxl import load_workbook
if len(sys.argv)<4:raise SystemExit('usage: python 01_context.py INPUTS RECONSTRUCTED RESULTS')
E,X,root=[Path(s).resolve() for s in sys.argv[1:4]]
root.mkdir(exist_ok=True,parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def table(name,cols,records):
 b=io.StringIO(newline='')
 writer=csv.writer(b);writer.writerow(cols);writer.writerows(records)
 p=root/name;data=b.getvalue().encode('utf-8-sig')
 if p.exists():assert p.read_bytes()==data, p.name
 else:p.write_bytes(data)
 print(name, len(records))
def bol(f,delimiter='\t'):
 with (E/'01_Bolton'/f).open(encoding='latin1',newline='') as b:return list(csv.DictReader(b,delimiter=delimiter))
allcc=bol('clinical_fin_minimum.txt')
cc=defaultdict(list)
for row in allcc:cc[row['leukgen_sample_id']].append(row)
blank=lambda x:x.lower().strip()in{'na','na.','n/a','','none','missing','unknown','8888','9999'}
org=bol('masterdf_wide_minimum.txt');a=[z for z in org if not blank(z['site'])]
def samp(z):return z['TARGET_NAME']
def con(z):return cc[samp(z)][0]
assert len(a)==421 and all(len(cc[samp(z)])==1 for z in a)
def patient(z):return con(z)['leukgen_individualid']
freq=Counter(patient(z)for z in a)
m=bol('idMapping_RNA_clinical.csv',',')
mr={x['leukgen_sample_id']:x['rnaId']for x in m};kk=set(z['mergeid']for z in bol('RNA.clusters.minimum.txt'))
assert len(mr)==len(kk)==len(set(mr.values()))==200
gn=('ARID1A','PIK3CA')
elig=[z for z in a if con(z)['tumour_type_bin']=='primary' and not blank(patient(z)) and freq[patient(z)]==1 and z['has_leukgen_data']=='TRUE'and all(z[gen]in('0','1')for gen in gn)]
keep=sorted([z for z in elig if samp(z)in mr and z['has_rna']=='1'and z['mergeid']in kk],key=lambda z:(z['site'],samp(z)))
grp=lambda z:''.join(z[k]for k in gn)
assert len(elig)==412 and len(keep)==len(set(map(patient,keep)))==197
assert Counter(map(grp,keep))=={'00':71,'10':45,'01':27,'11':54}

def readz(f):
 with np.load(X/f,allow_pickle=False)as q:return {k:q[k]for k in q}
D=readz('01_输入核验/06_仅开发.npz')
Z=readz('01_输入核验/09_匿名外部RNA.npz')
W=readz('02_开发与封存/05_开发规则.npz')
V=readz('03_RNA预测封存/s92_all.npz')
Q=readz('04_外部评价/01_外部参照.npz')
boot=readz('04_外部评价/03_10000轮整例次数.npz')['b'].astype(float)
assert all(np.array_equal(D['nm'],q['nm'])for q in(Z,W))
assert W['main'].sum()==118 and V['names'][0]==W['names'][0]=='main'
sg=np.array(list(map(grp,keep)))
assert np.array_equal(D['s'],[q['site']for q in keep]) and np.array_equal(D['y'],[[int(q[g])for g in gn]for q in keep])
assert np.array_equal(D['un'],[int(con(q)['pre_tx']=='not pretreated')for q in keep])
assert np.array_equal(D['nod'],[int('distant'not in con(q)['tumour_type'])for q in keep])
check=bol('masterdf.som.onco.minimum.txt')
genes=['ARID1A','PIK3CA','TP53','PTEN','PIK3R1']
for g in genes:
 assert {samp(q)for q in keep if q[g]=='1'}=={samp(q)for q in check if q['gene']==g}&set(map(samp,keep))
 assert set(q[g]for q in keep)<={'1','0'}
nc=lambda d:any(d[k]=='not_OCCC'for k in ['QC_check_comment','check_comment'])
ncases=[q for q in allcc if nc(q)]
assert not any(nc(con(q))for q in keep)
assert not any(q['leukgen_sample_id']in set(map(samp,keep))for q in ncases)
print('not_OCCC comments, rows, outside analysed material',len(ncases),sum(nc(con(q))for q in keep))
def book(n,s):
 w=load_workbook(next((E/'02_Struzinska').glob(f'*MOESM{n}_*.xlsx')),data_only=True,read_only=True)
 try:return list(w[s].values)
 finally:w.close()
dna=book(2,'mutation spectrum');rna=book(3,'Raw RPKM data')
xml={r[0]:dict(zip(dna[0],r))for r in dna[1:-1]}
rkeys=[int(c.split()[0])for c in rna[0][1:]]
ids=sorted(set(rkeys)&xml.keys())
assert len(ids)==92 and len(set(rkeys))==len(rkeys)==105 and len(xml)==len(dna)-2==100
hkey=hashlib.sha256(','.join(map(str,ids)).encode()).hexdigest()
assert hkey==json.loads((X/'01_输入核验/10_连接顺序摘要.json').read_text('utf-8-sig'))['主外部']['ID顺序SHA']
ext=[xml[i]for i in ids]
present=lambda v:v is not None and bool(str(v).strip())
wx=[{g:str(int(present(r[g])))for g in genes}for r in ext]
eg=Q['g']
assert np.array_equal(eg,[grp(r)for r in wx])and np.array_equal(Q['tp'],[r['TP53']=='1'for r in wx])
assert np.allclose(Q['pur'],[100*r['% TU buněk']if isinstance(r['% TU buněk'],(int,float))else np.nan for r in ext],equal_nan=True)
assert np.allclose(Q['dep'],[r['Average Coverage']for r in ext])
levels=['00','10','01','11']
assert all(np.all(boot[:,eg==g].sum(1)==sum(eg==g))for g in levels)
def fit(mask):
 # Solve the same weighted least squares directly from the stacked pairs
 cols=W['main'];xd=D['x'][:,cols];out=[]
 for t in range(2):
  blocks=[];sw=[]
  for s in sorted(set(D['s'])):
   ok=mask&(D['s']==s)
   pos=xd[ok&(D['y'][:,t]==1)];neg=xd[ok&(D['y'][:,t]==0)]
   if not len(pos)*len(neg):continue
   blocks.append(np.sign(pos[:,None,:]-neg[None,:,:]).reshape(-1,118))
   sw.append(len(pos)*len(neg)/(len(pos)+len(neg)))
  weights=np.asarray(sw)/sum(sw)
  sq=np.sqrt(np.concatenate([np.full(len(a),w/len(a))for w,a in zip(weights,blocks)]))
  xx=np.vstack((np.vstack(blocks)*sq[:,None],np.eye(118)))
  yy=np.concatenate((sq,np.zeros(118)))
  out.append(np.linalg.lstsq(xx,yy,rcond=None)[0])
 return np.stack(out)
def score(b):
 x=Z['s92'][:,W['main']];i,j=np.triu_indices(len(x),1)
 assert np.array_equal(i,V['i'])and np.array_equal(j,V['j'])
 y=b@np.sign(x[i]-x[j]).T
 v=np.where(abs(y)<=1e-12,0,np.sign(y)).astype('int8')
 assert not np.any(v==0)
 z=np.zeros((2,len(x),len(x)),int);z[:,i,j]=v;z[:,j,i]=-v
 return z
bt=np.array([q['TP53']=='1'for q in keep])
b0=fit(np.ones(len(keep),bool))
assert np.max(abs(b0-W['w'][0][:,W['main']]))<1e-11
d0=score(b0); assert np.array_equal(d0[:,V['i'],V['j']],V['v'][0])
d1=score(fit(~bt))
print('baseline 8372 directions reproduced; largest coef delta',np.max(abs(b0-W['w'][0][:,W['main']])))
bb=np.vstack((np.ones((1,len(eg))),boot))

def flags(rows,what):
 return np.array([any(z[q]=='1' for q in what)for z in rows])
bg={s:(flags(keep,w),flags(wx,w))for s,w in [('R',['PTEN','PIK3R1']), ('PTEN',['PTEN']), ('PIK3R1',['PIK3R1']),('TP53',['TP53'])]}
for l,(length,targets) in enumerate([(197,(35,18,21,37)),(92,(8,5,4,9))]):
 assert all(len(p[l])==length for p in bg.values())and tuple(int(p[l].sum()) for p in bg.values())==targets
for g in genes:
 assert set(q[g]for q in elig)<={'0','1'}
 assert {samp(q)for q in elig if q[g]=='1'}=={samp(q)for q in check if q['gene']==g}&set(map(samp,elig))
unpaired=[z for z in elig if samp(z)not in set(map(samp,keep))]
external_all=[{g:str(int(present(r[g])))for g in genes}for k,r in sorted(xml.items())]
external_extra=[{g:str(int(present(r[g])))for g in genes}for k,r in sorted(xml.items())if k not in ids]
assert len(unpaired)==215 and len(external_extra)==8
groups_baseline=[('Bolton','paired',keep),('Bolton','other DNA',unpaired),('Bolton','DNA set',elig),('Struzinska','paired',wx),('Struzinska','other DNA',external_extra),('Struzinska','DNA set',external_all)]
for kind,k0 in [('paired',keep),('DNA set',elig)]:
 for src in sorted(set(z['site']for z in k0)):
  groups_baseline.append(('Bolton / '+str(src),kind,[z for z in k0 if z['site']==src]))
def count_ap(groups):
 out=[]
 for cohort,cohort_use,obs in groups:
  for lv in levels+['P0','P1','A0','A1','all']:
   z=[r for r in obs if lv=='all' or grp(r)==lv or (lv[0]in 'AP'and grp(r)['AP'.index(lv[0])]==lv[1])]
   t=Counter((r['PTEN'],r['PIK3R1'])for r in z)
   u=t['1','0'];v=t['0','1'];w=t['1','1']
   out.append([cohort,cohort_use,lv,len(z),u+w,v+w,w,u+v+w,len(z)-u-v-w,sum(r.get('TP53')=='1'for r in z)])
 return out
hdr=['cohort','scope','AP','n','PTEN','PIK3R1','both_extra','either_extra','neither_extra','TP53']
if __name__=='__main__':
 table('01_groups.csv',hdr,count_ap(groups_baseline))
 print('Sites included',[(s,len(q))for s,t,q in groups_baseline if t=='paired'])
