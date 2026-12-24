from pathlib import Path
import sys,runpy,math
out1,inputs0,rebuild0,res0,assets=[Path(t).resolve()for t in sys.argv[1:]]
sys.argv=[sys.argv[0],str(inputs0),str(rebuild0),str(out1)]
cfg=runpy.run_path(str(Path(__file__).resolve().parents[1]/'context/01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
import gzip
def norm(s):
    if type(s) in (float,int) and s==int(s):return int(s)
    return int(re.fullmatch(r'(?:Acc)?(\d+)',str(s).strip(),re.I)[1])
def ddi(n,s):
    w=load_workbook(next((E/'04_Dai').glob('*MOESM'+str(n)+'*.xlsx')),read_only=True,data_only=True)
    try: return list(w[s].values)
    finally:w.close()
def times(a):
    return {(norm(r[0]),str(r[1]))for r in ddi(4,a)[2:]if r[0]is not None and re.fullmatch(r'(?:Acc)?\d+',str(r[0]),re.I)}
pairs=times('Fig. 2c-f');assert len(pairs)==43 and pairs==times('Fig. 2g-h')
pre=sorted(p for p,t in pairs if t=='Pre')
meta={norm(s[0]):s[1]for s in ddi(3,'Survival')[1:]if s[0]is not None}
mutt=defaultdict(dict)
for i,j,k in ddi(3,'Mutational profile')[1:]:
    if i is None:continue
    z=norm(i);assert j not in mutt[z] or j not in genes
    mutt[z][j]=str(k)
assert len(meta)==len(mutt)==34 and len(pre)==29
assert all(meta[i]==int('ARID1A'in mutt[i])for i in pre)
gg=np.array([''.join(str(int(g in mutt[i]))for g in gn)for i in pre])
valid=np.array([bool(set(mutt[i])-{'NA'})for i in pre])
assert np.array_equal(gg,Q['gre'])and np.array_equal(valid,Q['rec'])
vpre=[i for i,ok in zip(pre,valid)if ok]
a0=defaultdict(lambda:defaultdict(set))
for r in check:
    if r['gene']in genes:a0[samp(r)][r['gene']].add(str(r['variant_class']))
entries=[];types=[];locs=[]
for tag,subject,ap,fld in [('Bolton',list(map(samp,keep)),sg,a0),('Struzinska',list(range(len(wx))),eg,{i:{g:str(v[g])for g in genes if present(v[g])}for i,v in enumerate(ext)}),('Dai pre',vpre,gg[valid],mutt)]:
    for a1 in levels+['All']:
        persons=[i for i,g0 in zip(subject,ap)if g0==a1 or a1=='All']
        profile=[fld[i]for i in persons]
        counts=[sum(k in f for f in profile)for k in genes]
        assert len(profile)>0
        entries.append([tag,a1,len(profile),*counts,sum('PTEN'in f or 'PIK3R1'in f for f in profile)])
        for t in genes:
            lab=Counter((' / '.join(sorted(f[t])) if type(f[t])is set else f[t])for f in profile if t in f)
            types.extend([[tag,a1,t,k,v] for k,v in sorted(lab.items())])
        if tag=='Dai pre':
            locs.append([a1,len(persons),sum(x!=0 for x in persons),sum(x==0 for x in persons),sum((x,'On')in pairs for x in persons)])
table('11_profiles.csv',['series','AP','n',*genes,'R_record'],entries)
table('12_profile_categories.csv',['series','AP','gene','source_record_pattern','patients'],types)
table('13_recurrent.csv',['AP','eligible_pre','tremelimumab_durvalumab','ipilimumab_nivolumab','also_on_treatment_excluded'],locs)
print('Pre',entries[-5:],locs[-1]);print([a for a in types if a[0]=='Dai pre' and a[1]=='All'])
# Check simple directed cycles. A win at one index is a loss at the other.
cycles=[]
for t in range(2):
  for a1 in ['All']+levels+['D patients']:
    mask=np.full(len(eg),True) if a1=='All' else ((eg=='10')|(eg=='01')if a1=='D patients'else eg==a1)
    v=d0[t][np.ix_(mask,mask)];k=(v>0).astype(np.int64)
    n=len(k);n3=math.comb(n,3);cy=int(np.trace(k@k@k)//3)
    assert np.trace(k@k@k)==cy*3 and cy==n3-sum(math.comb(m,2)for m in k.sum(1))
    cycles.append(['AP'[t],a1,n,n3,cy,cy/n3])
table('14_cycles.csv','target group n triples cycles fraction'.split(),cycles)
print(cycles[::6])
