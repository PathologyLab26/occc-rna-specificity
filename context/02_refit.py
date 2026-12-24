"""Paired developer and external case resampling. The genes, split, outcome,
pair orientation, ridge penalty and seeds are inherited from the original run.
The aggregate outputs contain no patient identifiers."""
import runpy
from pathlib import Path
cfg=runpy.run_path(str(Path(__file__).parent/'01_context.py'))
globals().update({k:v for k,v in cfg.items() if not k.startswith('_')})
draw=readz('10_独立复核/08_开发重抽计数与估计.npz')
rep=draw['n'].astype(np.float64)
assert rep.shape==(10001,197)and (rep[0]==1).all()and (rep.sum(1)==197).all()
assert draw['names'].tolist()==['S','D','T','T-D']
X0=D['x'][:,W['main']];Z0=Z['s92'][:,W['main']]
sites,src=np.unique(D['s'],return_inverse=True)
es=np.arange(len(eg))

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
for flt,(training,train_ok) in enumerate([('all',np.ones_like(bt)),('noR',~bg['R'][0]),('noTP53',~bt)]):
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
   if k==0:assert np.max(abs(u-(b0 if not flt else fit(train_ok))[gene]))<1e-10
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
 if flt==0:
  for t in [0,1]:
   assert np.max(abs(stats[:,0,0,[t,t+2]]-draw['metrics'][:,1,t,:2]))<1e-12
  assert np.max(abs(stats[:,0,0,4]-draw['same'][:,1]))<1e-12
 assert (stats[0,0,0,4]-181/266)**2<1e-22
 print('checked', training,flush=True)
def bounds(t):
 ok=t[1:][np.isfinite(t[1:])]
 return [float(t[0]),*map(float,np.quantile(ok,[.025,.975])),len(ok)]
result=[]
for flt,tr in enumerate(cn):
 for ex,label in enumerate(cn):
  if flt and ex and flt!=ex:continue
  for j,v in enumerate(stat_names):
   a=stats[:,flt,ex,j];base=stats[:,0,ex,j];locked=stats[:,0,0,j]
   result.append([tr,label,len(keep)-(sum(bg['R'if flt==1 else 'TP53'][0]) if flt else 0),int(masks[ex].sum()),v,*bounds(a),*bounds(a-base),*bounds(a-locked)])
table('04_refits.csv',['development','external','n_train','n_external','metric']+[pre+k for pre in ['value_','training_delta_','full_delta_']for k in ['observed','lo95','hi95','n_ok']],result)
print('finished seconds',round(time.monotonic()-time0,1))
