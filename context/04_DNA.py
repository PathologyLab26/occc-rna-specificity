"""Two public DNA series, plus a four-case context check. No RNA validation.
Inputs are archived source files. See sources.csv for direct, public URLs.
No redistribution of row-level records."""
import runpy
from pathlib import Path
cfg=runpy.run_path(str(Path(__file__).parent/'01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
assert len(sys.argv)==5
extra=Path(sys.argv[4]).resolve()
base=extra/'cBio'
m=base/'msk_impact_50k_2026'
def readj(n,loc=m):return json.loads((loc/(str(n)+'.json')).read_bytes())
def field(name,folder=m):
 d=readj(name,folder)
 v={r['sampleId']:r['value'] for r in d}
 assert len(v)==len(d)
 return v
tree=readj('50kids',base);states={v['sampleId']:v['patientId']for v in tree if v['value']=='CCOV'}
pan=field('panel_code');kind=field('specimen');codes=field('cancertype')
assert len(set(states.values()))==143 and len(states)==149
assert len({r['sampleId']for r in tree})==len(tree)==54331
assert set(states)=={k for k,v in codes.items()if v=='Clear Cell Ovarian Cancer'} and set(states)<=set(readj('mutlist'))
by_patient=defaultdict(list)
for k,p in states.items():by_patient[p].append(k)
all_panels=set(pan[k]for k in states)
assert all_panels=={'IMPACT341','IMPACT410','IMPACT468','IMPACT505'}
for p in all_panels:
 aa=readj(p.replace('IMPACT','panel'))
 assert aa['genePanelId']==p and set(genes)<={v['hugoGeneSymbol']for v in aa['genes']}
g1=[j for x in by_patient.values() if sum(kind[k]=='Primary'for k in x)==1 for j in x if kind[j]=='Primary']
g2=[z[0]for z in by_patient.values() if len(z)==1 and kind[z[0]]=='Primary']
g3=[min(z,key=lambda k:(kind[k]!='Primary',k))for z in by_patient.values()]
assert len(set(states[t]for t in g1))==len(g1)and set(g2)<=set(g1)<=set(g3) and len(g3)==143
mt={};uncertain=defaultdict(set);inventory=[]
for sym,k in zip(genes,[8289,5290,'TP53',5728,5295]):
 records=readj(k);sub=[r for r in records if r['sampleId']in states]
 assert len(records)<(90000 if sym=='TP53'else 20000)
 assert {r['gene']['hugoGeneSymbol']for r in records}=={sym}
 assert all(r['studyId']=='msk_impact_50k_2026'and r['molecularProfileId'].endswith('_mutations')and r['patientId']==states[r['sampleId']]for r in sub)
 allowed={'Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Missense_Mutation','Splice_Site','In_Frame_Del','In_Frame_Ins','Nonstop_Mutation','Translation_Start_Site'}
 inc=[a for a in sub if a['mutationStatus']=='SOMATIC' and a['mutationType']in allowed]
 mt[sym]=inc
 inventory.append([sym,len(records),len(sub),len(inc),len(set(r['sampleId']for r in inc)),len(set(r['sampleId']for r in inc)&set(g1))])
 for a in sub:
  if a not in inc:
   assert a['mutationStatus']=='UNKNOWN'and a['mutationType']in allowed
   uncertain[sym].add(a['sampleId'])
table('06_MSK_audit.csv',['gene','study_variants','CCOV_variants','eligible_variants','all_CCOV_samples_with_record','one_primary_samples_with_record'],inventory)
cna=readj('PTEN_cna');assert all(v['entrezGeneId']==5728 for v in cna)and set(states)<=set(readj('cna_list'))
dele={q['sampleId']for q in cna if q['alteration']==-2}&set(states)
def msk(lst,mode='main'):
 d={s:{g:'0'for g in genes}for s in lst}
 for gene in genes:
  for v in mt[gene]:
   k=v['sampleId']
   if k not in d:continue
   if mode=='strict'and gene=='ARID1A'and v['mutationType'] not in ('Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Splice_Site'):continue
   if mode=='strict'and gene=='PIK3CA'and not re.fullmatch('(E542|E545|H1047)[A-Z]',v['proteinChange']):continue
   d[k][gene]='1'
 if mode=='inclusive':
  for g,ss in uncertain.items():
   for k in set(d)&ss:d[k][g]='1'
 if mode=='deletion':
  for k in set(d)&dele:d[k]['PTEN']='1'
 return list(d.values())
mgroups=[('MSK-50K','one primary',msk(g1)),('MSK-50K','single CCOV specimen and primary',msk(g2)),('MSK-50K','one per patient primary first',msk(g3)),('MSK-50K','one primary narrow A and P',msk(g1,'strict')),('MSK-50K','one primary include PTEN -2',msk(g1,'deletion'))]
mgroups.append(('MSK-50K','one primary include UNKNOWN',msk(g1,'inclusive')))
mgroups.append(('MSK-50K','one primary omit UNKNOWN specimens',msk([s for s in g1 if all(s not in sv for sv in uncertain.values())])))
print('Uncertain records',[(g,len(v),len(v&set(g1)))for g,v in uncertain.items()])
for s0,xx in [('paired',keep),('DNA set',elig)]:
 mgroups.append(('Bolton minus MSK',s0,[r for r in xx if r['site']!='MSK']))
print('CCOV unique primary / one sample primary / all patients / PTEN -2 primary',len(g1),len(g2),len(g3),len(dele&set(g1)),flush=True)
def sheet(f):
 w=load_workbook(f,data_only=True,read_only=True)
 try:return list(w.active.values)
 finally:w.close()
sv=sheet(next((extra/'PMC10243386').glob('*2772.xlsx')))
assert sv[0][:3]==('Sample_ID','Name','Gene') and len(sv)==331
q=sv[1:];sids={r[1]for r in q}
assert len(sids)==len(set(r[0]for r in q))==len(set((r[0],r[1])for r in q))==59
assert set('P'+str(t)for t in range(1,62))-sids=={'P50','P9'}
def yeset(mode):
 data={k:{g:'0'for g in genes}for k in sorted(sids)}
 for rec in q:
  k,g,t=rec[1],rec[2],rec[10]
  if g not in genes:continue
  if t in ('cn_amp','cn_del','large_genomic_rearrangement','fusion','gene_fusion'):continue
  if mode=='strict' and g=='ARID1A' and t not in ('frameshift_variant','stop_gained','splice_acceptor_variant','splice_donor_variant'):continue
  if mode=='strict' and g=='PIK3CA' and not re.fullmatch(r'(?:p\.)?(E542|E545|H1047)[A-Z]',str(rec[14])):continue
  data[k][g]='1'
 return list(data.values())
yy=yeset('main')
assert [sum(int(v[g])for v in yy)for g in ['ARID1A','PIK3CA']]==[30,29]and sum(grp(v)=='11'for v in yy)==20
mgroups.append(('Ye','listed IDs only',yy))
mgroups.append(('Ye','listed IDs narrow A and P',yeset('strict')))
lt=sheet(next((extra/'PMC11063555').glob('*s5.xlsx')))
assert lt[1][0:2]==('Sample','Histology')and lt[1][7]=='Gene'
lc={r[0]:{g:'0'for g in genes}for r in lt[2:]if r[1]=='CC'}
assert len(lc)==4
for r in lt[2:]:
 if r[1]=='CC'and r[7]in genes:lc[r[0]][r[7]]='1'
mgroups.append(('Linder','CC ovarian tissue S5',list(lc.values())))
zrows=count_ap(mgroups)
table('07_DNA.csv',hdr,zrows)
print([r[:8]for r in zrows if r[2]=='10'])
