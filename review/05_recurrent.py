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

pre_v=readz('03_RNA预测封存/r29_all.npz')
rv=np.zeros((2,29,29),dtype=int)
rv[:,pre_v['i'],pre_v['j']]=pre_v['v'][0];rv=rv-rv.transpose(0,2,1)
ix=np.flatnonzero(valid);rdisc=rv[:,ix[:,None],ix[None,:]]
x=Z['r29'][valid][:,W['main']]
p,q=np.triu_indices(len(ix),1);h=b0@np.sign(x[p]-x[q]).T
assert np.all(abs(h)>1e-12)and np.array_equal(np.sign(h),rdisc[:,p,q])
rr=np.array([bool({'PTEN','PIK3R1'}&set(mutt[i]))for i in vpre])
tt=np.array(['TP53'in mutt[i]for i in vpre])
extra0=bg['R'][1]
rows1=[];rows2=[]
for series,g,vv,r0,tp in [('Dai pre',gg[valid],rdisc,rr,tt),('Struzinska',eg,d0,extra0,Q['tp'])]:
 i,j=np.triu_indices(len(g),1)
 within=(g[i]==g[j]);agree=vv[0,i,j]==vv[1,i,j]
 for tag,ok in [('All',np.ones(len(g),bool)),('No R',~r0),('No TP53',~tp),('No R or TP53',~r0&~tp)]:
  for a1 in ['All']+levels:
   b=within&ok[i]&ok[j]&((a1=='All')|(g[i]==a1))
   rows2.append([series,tag,a1,int(sum(ok&((a1=='All')|(g==a1)))),len(np.unique(np.r_[i[b],j[b]])),sum(b),sum(agree[b]),agree[b].mean()if np.any(b)else ''])
 a=(g=='10');b=(g=='01')
 specs=[('All',a,b),('A side R',a&r0,b),('A side no R',a&~r0,b),('P side TP53',a,b&tp),('P side no TP53',a,b&~tp),('Neither side R or TP53',a&~(r0|tp),b&~(r0|tp))]
 for name,lhs,rhs in specs:
  sub=np.where(lhs[:,None]&rhs[None,:])
  ya,yp=vv[0][sub]==1,vv[1][sub]==-1
  assert len(ya)==lhs.sum()*rhs.sum()
  rows1.append([series,name,sum(lhs),sum(rhs),len(ya),sum(ya),sum(yp),sum(ya&yp),sum(~ya&~yp),sum(ya&~yp),sum(~ya&yp),sum(ya!=yp)])
assert rows1[0][4:9]==[21,7,16,5,3] and rows1[6][4:9]==[266,147,158,62,23]
table('15_D_by_background.csv','series restriction A_only_n P_only_n pairs A_correct P_correct joint_correct joint_error both_choose_A both_choose_P same'.split(),rows1)
table('16_W_by_background.csv','series restriction group n contributors pairs same W'.split(),rows2)
# Explicitly distinguish the five sites that provide both fixed-background strata.
pen=rows(out1/'03_penalty.csv');values=[]
for target in 'AP':
 for lam in ['0.1','1.0','10.0']:
  crop=[r for r in pen if r['evaluation']=='Held-out source' and r['source']!='All' and r['target']==target and r['lambda']==lam]
  ok=[r for r in crop if r['S']!=''];direct=[r for r in crop if r['D']!='']
  assert len(ok)==5 and len(direct)==6
  def wavg(x,l):return sum(int(r['k'+l])for r in x)/sum(int(r['n'+l])for r in x)
  values.append([target,lam,len(ok),np.mean([float(r['S'])for r in ok]),(wavg(ok,'0')+wavg(ok,'1'))/2,(wavg(crop,'0')+wavg(crop,'1'))/2,len(direct),np.mean([float(r['D'])for r in direct]),wavg(direct,'D')])
table('17_source_weights.csv','target lambda sites_S S_mean S_pool5 S_all_available sites_D D_mean D_pool6'.split(),values)
print(*rows1[:6],sep='\n')
