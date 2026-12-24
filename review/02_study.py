from pathlib import Path
import sys,runpy,math
out1,inputs0,rebuild0,res0,assets=[Path(t).resolve()for t in sys.argv[1:]]
sys.argv=[sys.argv[0],str(inputs0),str(rebuild0),str(out1)]
cfg=runpy.run_path(str(Path(__file__).resolve().parents[1]/'context/01_context.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
# Expand the originally specified ridge solver without choosing a penalty on held-out performance.
def refit(mask,lam):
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
  xx=np.vstack((np.vstack(blocks)*sq[:,None],np.sqrt(lam)*np.eye(118)))
  yy=np.concatenate((sq,np.zeros(118)))
  out.append(np.linalg.lstsq(xx,yy,rcond=None)[0])
 return np.stack(out)

eq=lambda v:v[:,None]==v[None,:]
choose=lambda v:np.triu(v,k=1)
ccrna={z['mergeid']:int(z['rnaCluster'])for z in bol('RNA.clusters.minimum.txt')}
c=np.array([ccrna[z['mergeid']]for z in keep])
assert set(c)=={1,2}
dsite=D['s'];src=sorted(set(dsite));xd=D['x'][:,W['main']];xe=Z['s92'][:,W['main']]
def calc(x,wt,idx):
 i,j=np.triu_indices(len(x),1)
 v=wt@np.sign(x[i]-x[j]).T
 assert abs(v).min()>1e-12
 out=np.zeros((2,len(x),len(x)),np.int8);out[:,i,j]=np.sign(v);return out-out.transpose(0,2,1)
def by_site(lam):
 scoremat=np.zeros((2,197,197),np.int8)
 for s in src:
  mask=(dsite!=s);i=np.flatnonzero(~mask)
  if len(i)<2:continue
  scoremat[:,i[:,None],i[None,:]]=calc(xd[i],refit(mask,lam),i)
 assert (np.abs(scoremat[0])== (eq(dsite)&~np.eye(len(c),dtype=bool))).all()
 return scoremat
def kcount(keep1,m,v):
 i,j=np.where(choose(m&keep1));same=(v[0,i,j]==v[1,i,j])
 assert np.all(abs(v[:,i,j])==1)
 return [len(np.unique(np.r_[i,j])),len(i),int(same.sum()),same.mean()if len(i)else '']
lout=[];cout=[];xout=[];dout=[];all197=eq(dsite)&eq(sg)
for lam in [.1,1.,10.]:
 vv=by_site(lam);extmat=score(refit(np.ones(len(c),bool),lam))
 if lam==1:
  assert np.array_equal(extmat,d0)
  for sub in ['All']+src:
   ok1=all197 if sub=='All'else all197&(dsite==sub)[:,None]
   for ap in ['All']+levels:
    ok2=ok1 if ap=='All'else ok1&(sg==ap)[:,None]
    for k,oo in [('All',np.ones_like(eq(c))),('Same',eq(c)),('Both 1',eq(c)&(c==1)[:,None]),('Both 2',eq(c)&(c==2)[:,None]),('Different',~eq(c))]:
     if np.any(choose(ok2&oo)):cout.append([sub,ap,k,*kcount(ok2,oo,vv)])
 for tag,g,z,valid in [('Held-out source',sg,vv,eq(dsite)),('External',eg,extmat,np.ones_like(eq(eg)))]:
  special=['All']+(src if tag=='Held-out source'else [])
  for sub in special:
   test=valid if sub=='All'else valid&(dsite==sub)[:,None]
   for t in range(2):
    parts=[]
    for l,(a1,b1)in zip(['C0','C1','B','D'],[(1+t,0),(3,2-t),(3,0),(1+t,2-t)]):
     i,j=np.where(test&(g==levels[a1])[:,None]&(g==levels[b1])[None,:])
     h=z[t,i,j]
     assert np.all(np.abs(h)==1)
     parts.append([len(i),int((h==1).sum()),float((h==1).mean())if len(h)else ''])
     if lam==1 and tag=='External' and l!='B':
      a=bb[:,i]; b=bb[:,j];w=a*b
      acc=w@(h==1)/w.sum(1);dout.append([t,l,acc])
    ss=(parts[0][2]+parts[1][2])/2 if min(parts[0][0],parts[1][0]) else ''
    lout.append([tag,sub,lam,'AP'[t],*sum(parts,[]),ss,*kcount(eq(g),test,z)])
table('02_cluster_W.csv','source AP cluster contributors pairs same W'.split(),cout)
table('03_penalty.csv','evaluation source lambda target n0 k0 c0 n1 k1 c1 nB kB B nD kD D S W_contributors W_pairs W_same W'.split(),lout)
r_e=bg['R'][1]
all92=eq(eg);tp1=Q['tp'].astype(bool)
pur1=Q['pur'];known=np.isfinite(pur1)
same_extra=eq(bg['PTEN'][1])&eq(bg['PIK3R1'][1])
t0=(~r_e)[:,None]&(~r_e)[None,:];nt=(~tp1)[:,None]&(~tp1)[None,:]
close=(abs(pur1[:,None]-pur1[None,:])<=10)
for desc,m0 in [('All',all92),('Both R absent',t0),('Both extra genes fixed',same_extra),('TP53 fixed',eq(tp1)),('Both TP53 absent',nt),('Fractions recorded',known[:,None]&known[None,:]),('Gap at most 10 pp',close),('Both R and TP53 absent',t0&nt),('Both extra genes and TP53 fixed, gap at most 10 pp',same_extra&eq(tp1)&close)]:
 for a1 in ['All']+levels:
  gr=all92 if a1=='All'else all92&(eg==a1)[:,None]
  xout.append([desc,a1,*kcount(gr,m0,d0)])
assert xout[0][2:5]==[92,1103,800]
table('04_external_W.csv','restriction AP contributors pairs same W'.split(),xout)
rhalf=[];summary={(r['规则'],r['指标']):r for r in rows(X/'04_外部评价/06_主外部两问.csv')}
for t in range(2):
 pv={l:a1 for tt,l,a1 in dout if tt==t}
 for lab,arr in [('S',(pv['C0']+pv['C1'])/2),('D',pv['D'])]:
  orig=summary['AP'[t],lab]
  for part,vv0 in [('full',arr[1:]),('1-5000',arr[1:5001]),('5001-10000',arr[5001:])]:
   lo,hi=np.quantile(vv0,[.0125,.9875]);rhalf.append(['AP'[t],lab,part,len(vv0),arr[0],lo,hi])
   if part=='full':assert np.allclose([arr[0],lo,hi],[float(orig[k])for k in ['估计','下限','上限']],rtol=0,atol=2e-13)
table('05_boot_stability.csv','rule comparison resamples n estimate lower upper'.split(),rhalf)
qc=[];qcs=[];nm=W['nm'][W['main']].tolist()
def rank0(a):
 x,inv,n=np.unique(a,return_inverse=True,return_counts=True)
 return (np.cumsum(n)-(n-1)/2)[inv]
med=[]
for lab,v in [('Bolton',xd),('Struzinska',xe),('Dai pre',Z['r29'][Q['rec']][:,W['main']])]:
 i,j=np.triu_indices(len(v),1);assert np.isfinite(v).all()
 m0=np.median(v,0);med.append(m0)
 for g,x,vv0 in zip(nm,v.T,rank0(m0)):
  qc.append([lab,g,len(x),int(sum(~np.isfinite(x))),int(sum(x==0)),len(np.unique(x)),*np.quantile(x,[0,.25,.5,.75,1]),len(i),int(sum(x[i]==x[j])),np.mean(x[i]==x[j]),vv0])
 qcs.append([lab,*v.shape,v.size,int((v==0).sum()),int((v[i]==v[j]).sum()),len(i)*len(nm),np.max((v[i]==v[j]).mean(0)),np.corrcoef(rank0(med[0]),rank0(m0))[1,0]])
table('06_rna_qc.csv','series symbol n missing zero distinct minimum q25 median q75 maximum pairs ties tied_fraction median_rank'.split(),qc)
table('07_rna_summary.csv','series n genes values zero ties comparisons max_gene_tie_fraction median_rank_rho_vs_Bolton'.split(),qcs)
table('08_case_mix.csv','source AP n rna_cluster_1 rna_cluster_2 TP53_record R_record'.split(),[[s0,ap,len(ix),int(sum(c[ix]==1)),int(sum(c[ix]==2)),int(sum(bt[ix])),int(sum(bg['R'][0][ix]))]for s0 in ['All']+src for ap in ['All']+levels if len(ix:=np.where(((dsite==s0)|(s0=='All'))&((sg==ap)|(ap=='All')))[0])])
