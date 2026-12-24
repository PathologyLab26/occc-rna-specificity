"""Reconcile fixed comparisons and assess single-source/patient influence."""
from pathlib import Path
import runpy
cfg=runpy.run_path(str(Path(__file__).parent/'01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
mask_all=np.ones(92,bool);dev_all=np.ones(197,bool)
def met(d,z):
 def f(t,i,j):
  return d[t][np.ix_((eg==i)&z,(eg==j)&z)]
 sa=.5+.25*(f(0,'10','00').mean()+f(0,'11','01').mean())
 sp=.5+.25*(f(1,'01','00').mean()+f(1,'11','10').mean())
 a=f(0,'10','01');p=f(1,'10','01')
 assert np.all(a*p!=0)
 ag=int((a==p).sum());wr=int(((a<0)&(p>0)).sum());right=int(((a>0)&(p<0)).sum())
 assert ag+wr+right==a.size
 return [sa,sp,(a>0).mean(),(p<0).mean(),ag/a.size],[*a.shape,a.size,int((a>0).sum()),int((p<0).sum()),right,wr,ag,int(((a==p)&(a==1)).sum()),int(((a==p)&(a==-1)).sum())]
names=['S_A','S_P','D_A','D_P','same_D']
ex_sets={'all':mask_all,**{'no'+k:~e for k,(b,e)in bg.items()}}
counts=[];pred=[];sol={}
for spec,mask in [('all',dev_all),('noR',~bg['R'][0]),('noTP53',~bt)]:
 d=score(fit(mask));sol[spec]=d
 for key,b1 in ex_sets.items():
  if spec!='all'and key not in ('all',spec):continue
  v,t=met(d,b1)
  counts.append([spec,key,mask.sum(),b1.sum(),*t,*v])
  if key in ['all','noR','noTP53']:
   prior={r['metric']:float(r['value_observed'])for r in rows(root/'04_refits.csv')if r['development']==spec and r['external']==key}
   assert max(abs(i-prior[k])for i,k in zip(v,names))<1e-12
  for g,f in [('10','01'),('01','10')]:
   m=(eg==g)&b1;r=(eg==f)&b1
   w=(d[0][np.ix_(m,r)]==d[1][np.ix_(m,r)]).sum(1)
   for k,n in sorted(Counter(w).items()):pred.append([spec,key,g,m.sum(),r.sum(),k,n])
table('02_direct.csv',['training','test','n_train','n_test','A_only','P_only','pairs','A_wins','P_wins','both_correct','both_wrong','same','same_choose_A','same_choose_P',*names],counts)
table('03_burden.csv',['training','test','group','cases','comparators','same_per_case','cases_at_count'],pred)
# R-only contrasts in the primary external data. Count how many distinct cases contribute.
excat=np.where(np.isin(eg,['01','11']),'P',np.where(bg['R'][1],'R','N'))
xx=[]
for a in ['0','1']:
 for l,j in [('P','R'),('R','N'),('P','N')]:
  m=(excat==l)&np.array([v.startswith(a)for v in eg]);r=(excat==j)&np.array([v.startswith(a)for v in eg])
  for t,gene in enumerate(['A','P']):
   w=d0[t][np.ix_(m,r)];xx.append([a,l,j,gene,m.sum(),r.sum(),w.size,(w>0).sum()])
table('14_external_extra.csv',['A','left','right','rule','n_left','n_right','pairs','left_choices'],xx)
# Influence. Drop individual training sources or leave out one individual from both alternatives.
X0=D['x'][:,W['main']].astype(float)
pre=[]
for t in [0,1]:
 i,j=np.where((D['s'][:,None]==D['s'])&(D['y'][:,t,None]==1)&(D['y'][:,t]==0))
 pre.append((i,j,np.sign(X0[i]-X0[j])))
def fast(mask):
 num=Counter(D['s'][mask]);wt=np.array([1./max(num[s],1)for s in D['s']])
 co=[]
 for i,j,xx in pre:
  ok=mask[i]&mask[j];x=xx[ok];ww=wt[i[ok]];ww/=ww.sum()
  co.append(np.linalg.solve((x.T*ww)@x+np.eye(x.shape[1]),ww@x))
 return np.stack(co)
site_out=[];individual=[]
for idx,s in enumerate(['all',*sorted(set(D['s']))]+list(range(197))):
 ix=dev_all if s=='all'else (D['s']!=s if isinstance(s,(str,np.str_))else np.arange(len(keep))!=s)
 data=[]
 for ok in (ix,ix&~bg['R'][0]):
  u=fast(ok)
  if idx<10:assert abs(u-fit(ok)).max()<1e-10
  data.append(np.array(met(score(u),mask_all)[0]))
 delta=data[1]-data[0]
 if idx<9:site_out.extend([[s,ix.sum(),(ix&~bg['R'][0]).sum(),v,a,b,c]for v,a,b,c in zip(names,*data,delta)])
 else:individual.append(delta)
assert len(individual)==197 and len(site_out)==45
table('15_omit_source.csv',['omitted_source','n_all','n_noR','metric','full','noR','difference'],site_out)
ind=np.stack(individual)
drop=[]
for test_name,mask in [('all',mask_all),('noR',~bg['R'][1])]:
 ka=np.flatnonzero(mask&np.isin(eg,['10','01']))
 for model in ['all','noR']:
  z=np.stack([met(sol[model],mask&(np.arange(92)!=v))[0] for v in ka])
  drop.extend([['test',model,test_name,v,len(z),col.min(),col.max()]for v,col in zip(names,z.T)])
drop.extend([['training','noR minus all','all',v,len(ind),col.min(),col.max()]for v,col in zip(names,ind.T)])
table('16_omit_case.csv',['where','training','test','metric','runs','min','max'],drop)
