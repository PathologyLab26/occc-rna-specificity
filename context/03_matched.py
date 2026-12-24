"""Paired developer and external case resampling. The genes, split, outcome,
pair orientation, ridge penalty and seeds are inherited from the original run.
The aggregate outputs contain no patient identifiers."""
import runpy
from pathlib import Path
cfg=runpy.run_path(str(Path(__file__).parent/'01_context.py'))
globals().update({k:v for k,v in cfg.items() if not k.startswith('_')})
# Fixed external cases. Retain a random subset with exactly the R-free AP-by-source margins.
sites,src=np.unique(D['s'],return_inverse=True)
X0=D['x'][:,W['main']];Z0=Z['s92'][:,W['main']]
n=10001
rng=np.random.default_rng(2026122304)
rep=np.ones((n,197),float)
ix=bg['R'][0];rep[0]=~ix
perm_groups=[]
for k in range(len(sites)):
 for code in levels:
  loc=np.flatnonzero((src==k)&(sg==code));m=int(ix[loc].sum())
  if not m:continue
  rand=np.argsort(rng.random((n-1,len(loc))),axis=1)[:,:m]
  rep[1:,loc]*=1.
  rep[np.arange(1,n)[:,None],loc[rand]]=0
  assert (rep[:,loc].sum(axis=1)==len(loc)-m).all()
  perm_groups.append((len(loc),m))
assert (rep.sum(1)==162).all()
print('deletions; variable cells',sum(m for l,m in perm_groups if l!=m),sum(l!=m for l,m in perm_groups),flush=True)
bb=np.ones((n,len(eg)))
import time
time0=time.monotonic()
masks=[np.ones(len(eg),dtype=bool),~bg['R'][1],~bg['TP53'][1]]
cn=['all','noR','noTP53'];stat_names=['S_A','S_P','D_A','D_P','same_D','both_right_D','both_wrong_D']
stats=np.full((len(bb),3,3,len(stat_names)),np.nan)
# Independent inputs for the four ordered strata. Both A and P point from 10 to 01 for the direct block.
pairs=[]
for a0,b1 in [('10','00'),('11','01'),('01','00'),('11','10'),('10','01')]:
 p=np.where(eg==a0)[0];q=np.where(eg==b1)[0];i,j=np.repeat(p,len(q)),np.tile(q,len(p))
 pairs.append((i,j,np.sign(Z0[i]-Z0[j]).T.copy()))
def comp(v,w):
 return np.divide((v*w).sum(1),w.sum(1),out=np.full(len(w),np.nan),where=w.sum(1)>0)
for flt,training,train_ok in [(1,'matched',np.ones_like(bt))]:
 co=[]
 nr=rep*train_ok
 denoms=np.stack([nr[:,src==k].sum(1)for k in range(len(sites))],axis=1)
 assert (denoms.sum(1)==nr.sum(1)).all()
 for gene in [0,1]:
  idx=np.where(train_ok&(D['y'][:,gene]==1))[0];neg=np.where(train_ok&(D['y'][:,gene]==0))[0]
  p,q=np.where(src[idx,None]==src[neg])
  ip=idx[p];iq=neg[q]
  R0=np.sign(X0[ip]-X0[iq]);lab=src[ip]
  if not flt:assert len(ip)==[3006,2931][gene]
  def estimate(k):
   # A source with no remaining observations can contribute no pairs.
   w=nr[k,ip]*nr[k,iq]/np.maximum(denoms[k,lab],1)
   take=w>0;d=R0[take];w=w[take];w=w/w.sum()
   gram=(d.T*w)@d
   gram.flat[::119]+=1.
   u=np.linalg.solve(gram,w@d)
   if k==0:assert np.max(abs(u-(b0 if not flt else fit(~ix))[gene]))<1e-10
   if k in (29,671):
    # Expand patients independently, build an augmented least-squares solution.
    xx=[];source_weights=[]
    for l in range(len(sites)):
     tmp=np.where(src==l)[0];tmp=np.repeat(tmp,nr[k,tmp].astype(int))
     ap=tmp[D['y'][tmp,gene]==1];an=tmp[D['y'][tmp,gene]==0]
     if len(ap)*len(an)==0:continue
     xx.append(np.sign(X0[ap,None,:]-X0[an]).reshape(-1,118))
     source_weights.append(len(ap)*len(an)/len(tmp))
    scale=np.sqrt(np.concatenate([np.full(len(x),r/(sum(source_weights)*len(x)))for x,r in zip(xx,source_weights)]))
    u2=np.linalg.lstsq(np.vstack((np.vstack(xx)*scale[:,None],np.eye(118))),np.r_[scale,np.zeros(118)],rcond=None)[0]
    assert np.max(abs(u2-u))<1e-10
   return u

  co.append(np.stack([estimate(z)for z in range(len(nr))]))
  print(training,gene,round(time.monotonic()-time0,1),'s',flush=True)
 for k in range(0,len(nr),128):
  end=min(len(nr),k+128)
  for ex,mask in enumerate(masks):
   if ex and flt and ex!=flt:continue
   vals=[]
   for k0,(i,j,d)in enumerate(pairs):
    ww=bb[k:end,i]*bb[k:end,j]*(mask[i]&mask[j])
    def direction(t):
     z=co[t][k:end]@d
     return np.where(abs(z)<=1e-12,0,np.sign(z))
    if k0<4:vals.append(comp(.5+.5*direction(k0//2),ww))
    else:
     v=direction(0);u=direction(1)
     assert not (v==0).any()and not(u==0).any()
     vals.extend([comp(w,ww)for w in (v>0,u<0,v==u,(v>0)&(u<0),(v<0)&(u>0))])
   s=np.stack([.5*(vals[0]+vals[1]),.5*(vals[2]+vals[3]),*vals[4:]],1)
   assert np.allclose(s[:,4:].sum(1),1.,equal_nan=False)
   assert np.max(abs(s[:,2]+s[:,3]-s[:,4]-2*s[:,5]))<2e-12
   stats[k:end,flt,ex]=s

ref=rows(root/'04_refits.csv')
t=[]
for ex in (0,1):
 for j,key in enumerate(stat_names):
  s=stats[:,1,ex,j]
  m=next(r for r in ref if r['development']=='noR' and r['external']==cn[ex] and r['metric']==key)
  base=next(r for r in ref if r['development']=='all' and r['external']==cn[ex] and r['metric']==key)
  assert abs(s[0]-float(m['value_observed']))<1e-12
  q=np.quantile(s[1:],[.025,.5,.975])
  t.append([cn[ex],key,base['value_observed'],s[0],*q,len(s)-1])
table('05_matched.csv',['external','metric','train_all','train_noR','random_lo','random_med','random_hi','iterations'],t)
