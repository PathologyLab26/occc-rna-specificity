"""Check exactly what each clinical table records. No inferred patient eligibility."""
import runpy
from pathlib import Path
cfg=runpy.run_path(str(Path(__file__).parent/'04_DNA.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
# PMDA product information, section 17.1.1 note 2. List literal, not a regular expression by codon.
hot=frozenset('E542K E545A E545D E545G E545K Q546E Q546K Q546L Q546R H1047L H1047R H1047Y'.split())
assert len(hot)==12
def convert(s):return s.strip().removeprefix('p.')
def is_hot(v):return bool(hot&set(map(convert,v)))
def join(z,ps):
 v={g:z[g]for g in genes}
 v['H']=int(is_hot(ps))
 assert bool(ps)==(z['PIK3CA']=='1')and not any(convert(x).lower()in ('na','null','','none','n/a','-')for x in ps)
 return v
ps_b=defaultdict(list)
for r in check:
 if r['gene']=='PIK3CA':ps_b[samp(r)].append(r['VAG_PROTEIN_CHANGE'])
def tobol(zz):return [join(z,ps_b[samp(z)])for z in zz]
ps_m=defaultdict(list)
for r in mt['PIK3CA']:ps_m[r['sampleId']].append(r['proteinChange'])
def tomsk(g):return [join(r,ps_m[k])for k,r in zip(g,msk(g))]
ps_y=defaultdict(list)
for r in q:
 if r[2]=='PIK3CA':
  assert r[14]==r[3] or (r[14]=='NULL' and r[3]in ('p.E453del','p.C420R'))
  ps_y[r[1]].append(r[3])
def toye():return [join(r,ps_y[k])for k,r in zip(sorted(sids),yy)]
cg=extra/'CGMH'
c0=rows(cg/'CGMH-OCCC-table.csv')
with (cg/'CGMH-OCCC-WES.maf').open(encoding='utf-8-sig')as s:
 grouped=list(csv.DictReader(s,delimiter='\t'))
assert len(c0)==len({v['ID'] for v in c0})==102
assert {v['ID']for v in c0}=={r['Tumor_Sample_Barcode']for r in grouped}
coding={'Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Missense_Mutation','Splice_Site','In_Frame_Del','In_Frame_Ins','Nonstop_Mutation','Translation_Start_Site'}
mafc=defaultdict(lambda:defaultdict(list))
for row in grouped:
 if row['Hugo_Symbol']in genes and row['Variant_Classification']in coding:
  mafc[row['Tumor_Sample_Barcode']][row['Hugo_Symbol']].append(row['aaChange'])
cgx=[];cgx1=[]
for r in c0:
 c=r['ID'];f=mafc[c]
 p1=[] if r['PIK3CA']=='Wild type' else r['PIK3CA'].split(';')
 a={g:str(int(bool(f[g])))for g in genes}
 b0={g:(a[g] if g=='PTEN'else str(int(r[g]!='Wild type')))for g in genes}
 assert all(v in ('0','1')for v in b0.values())
 assert all(r[g]!=''for g in genes if g!='PTEN')
 if a!=b0:
  assert (r['ARID1A']=='(splicing)'or r['PIK3CA']=='H1047_H1048delinsRR')
 cgx.append(join(b0,p1));cgx1.append(join(a,f['PIK3CA']))
assert sum(r['ARID1A']=='1'for r in cgx)==68 and sum(r['PIK3CA']=='1'for r in cgx)==50
assert sum(x['H']!=y['H']for x,y in zip(cgx,cgx1))==0
table('08_CGMH.csv',hdr,count_ap([('Chao','reported plus PTEN coding',cgx),('Chao','coding MAF only',cgx1)]))
hh=[('Bolton','DNA set',tobol(elig)),('Bolton','paired',tobol(keep)),('Bolton','other DNA',tobol(unpaired)),
    ('Bolton minus MSK','DNA set',tobol([r for r in elig if r['site']!='MSK'])),('Chao','reported plus PTEN coding',cgx),('Chao','coding MAF only',cgx1),
    ('MSK-50K','one primary',tomsk(g1)),('MSK-50K','single CCOV specimen and primary',tomsk(g2)),
    ('MSK-50K','one per patient primary first',tomsk(g3)),('Ye','listed IDs only',toye())]
def class4(r):return 'H' if r['H']else 'O' if r['PIK3CA']=='1'else 'R' if '1'in (r['PTEN'],r['PIK3R1'])else 'N'
out=[]
for title,scope,ls in hh:
 for ag in ('all','0','1'):
  z=[r for r in ls if ag=='all'or r['ARID1A']==ag]
  ct=Counter(class4(r)for r in z)
  h,o,r,n=[ct[t]for t in 'HORN']
  assert h+o+r+n==len(z) and h+o==sum(t['PIK3CA']=='1'for t in z)
  out.append([title,scope,ag,len(z),h,o,r,n,h+o,h+o+r,o+r,
    sum(class4(t)=='H'and '1'in (t['PTEN'],t['PIK3R1'])for t in z),
    sum(class4(t)=='O'and '1'in (t['PTEN'],t['PIK3R1'])for t in z)])
table('09_exact.csv',['cohort','scope','A','n','listed12','other_P_no_listed','no_P_extra','no_P_no_extra','any_P','any_P_or_extra','wide_without_listed','H_plus_extra','other_P_plus_extra'],out)
print('n,H,O,R,N,P,wide,other+R')
for r in out:
 if r[2]=='all':print(r[:2],r[3:11])
# Non-equivalent tests in a published pathology table. The positive/negative strata are only author categories.
wb=load_workbook(next((extra/'PMC10316635').glob('*M1_ESM.xlsx')),read_only=True,data_only=True)
try:ss=list(wb.worksheets[1].values)
finally:wb.close()
ss=[dict(zip(ss[0],r))for r in ss[1:]]
assert len(ss)==len(set(r['PatientID']for r in ss))==57 and {t['sample_type'].strip()for t in ss}=={'primary'}
assert set(t['PI3KCA_mutation']for t in ss)=={None,'wt','p.H1047X','p.E542K','p.C420R'}
def ihc(v):
 assert v in (None,'negative','+','++','+++')
 return 'not listed' if not v else 'negative'if v=='negative'else 'staining'
h0=Counter((t['PI3KCA_mutation']or 'not listed',ihc(t['ARID1A']),ihc(t['PTEN']))for t in ss)
table('10_orthogonal.csv',['source_PCR_string','ARID1A_IHC','PTEN_IHC','n'],[[*k,n]for k,n in sorted(h0.items())])
