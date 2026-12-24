"""Train for an assay-level record versus a gene. All tests are internal to development.
Use all original variants and both new targets; retain the original sign."""
from pathlib import Path
import time,runpy
cfg=runpy.run_path(str(Path(__file__).parent/'05_exact.py'))
globals().update({k:v for k,v in cfg.items()if not k.startswith('_')})
now=time.monotonic()
pall=tobol(keep)
indices=np.array([class4(t)for t in pall])
assert Counter(indices)==dict(H=51,O=30,R=25,N=91)
dev_x=D['x'][:,W['main']].astype(float);y=D['y'];sources=D['s']
assert np.array_equal(np.isin(indices,['H','O']),y[:,1].astype(bool))
rflags=bg['R'][0]
sizes=Counter(sources);ssites=sorted(sizes)
rep=readz('10_独立复核/08_开发重抽计数与估计.npz')['n'].astype(float)
assert (rep[0]==1).all()and len(rep)==10001
defs=[('H','O'),('H','R'),('H','N'),('O','N'),('R','N'),('O','R'),('HO','RN'),('H','ORN')]
pieces=[];unique=[]
for l,h in defs:
 for restricted in [0,1]if (l,h)in [('H','O'),('H','N'),('O','N')]else [0]:
  v=(~rflags if restricted else np.ones_like(rflags))
  i,j=np.where((sources[:,None]==sources[None,:])&(y[:,0,None]==y[None,:,0])&(v&np.isin(indices,list(l)))[:,None]&(v&np.isin(indices,list(h)))[None,:])
  assert len(i)>0 and not set(i)&set(j)
  label=(l,h,'noR' if restricted else 'all')
  unique.append(label)
  pieces.append((i,j))
offsets=np.cumsum([0]+[len(z[0])for z in pieces])
i0,j0=(np.concatenate(v)for v in zip(*pieces))
M=np.sign(dev_x[i0]-dev_x[j0])

original=rows(root/'11_holdout.csv')
allres=[];bcase=[];origin=[];reference=None
is_p=np.isin(indices,['H','O'])
for method,active,yytrain in [('P',np.ones(197,bool),is_p),('H vs all others',np.ones(197,bool),indices=='H'),('H vs O',is_p,indices=='H')]:
 vote=np.zeros(len(i0))
 accum=np.zeros((len(rep),len(pieces),2))
 filt=np.zeros(len(i0),int)
 for src0 in ssites:
  test=np.flatnonzero(sources[i0]==src0);filt[test]+=1
  if not len(test):continue
  train=(sources!=src0)&active
  p0,q0=np.where((sources[:,None]==sources[None,:])&(train&yytrain)[:,None]&(train&~yytrain)[None,:])
  assert set(p0).isdisjoint(i0[test])and set(q0).isdisjoint(j0[test])
  assert np.all(train[p0]&train[q0])and not np.any(train[i0[test]]|train[j0[test]])
  va=np.sign(dev_x[p0]-dev_x[q0])
  sidx=np.unique(sources,return_inverse=True)[1];pos0=sidx[p0];den=np.stack([rep[:,(sources==b)&active].sum(1)for b in ssites],1)
  assert all(np.all(rep[:,sources==g].sum(1)==sizes[g])for g in ssites)
  def solve(n):
   w=rep[n,p0]*rep[n,q0]/np.maximum(1,den[n,pos0]);take=w>0
   if not take.any():return np.full(118,np.nan)
   mat=va[take];w=w[take];w/=w.sum()
   gram=(mat.T*w)@mat;gram.flat[::119]+=1.
   coef=np.linalg.solve(gram,w@mat)
   if n==0:
    if method=='P':assert np.max(abs(fit(train)[1]-coef))<1e-12
    sq=np.sqrt(w)
    exact=np.linalg.lstsq(np.vstack([mat*sq[:,None],np.eye(118)]),np.r_[sq,np.zeros(118)],rcond=None)[0]
    assert np.max(abs(exact-coef))<1e-12
   return coef
  a=i0[test];b=j0[test]
  for start in range(0,len(rep),128):
   end=min(start+128,len(rep))
   dirs=np.stack([solve(t)for t in range(start,end)])@M[test].T
   vx=.5+.5*np.where(abs(dirs)<=1e-12,0,np.sign(dirs))
   weights=rep[start:end,a]*rep[start:end,b]
   if start==0:vote[test]=vx[0]
   for idx,(l,h)in enumerate(zip(offsets[:-1],offsets[1:])):
    m0=(test>=l)&(test<h)
    if not m0.any():continue
    accum[start:end,idx,0]+=(weights[:,m0]*vx[:,m0]).sum(1)
    accum[start:end,idx,1]+=weights[:,m0].sum(1)
  print(method,src0,round(time.monotonic()-now,1),flush=True)
 assert np.all(filt==1)
 
 if reference is None:reference=accum.copy()
 for k,(l,h)in enumerate(zip(offsets[:-1],offsets[1:])):
  a=i0[l:h];b=j0[l:h];s=sources[a];z=vote[l:h]
  pos,neg=accum[:,k].T
  assert np.isfinite(z).all() and len(a)==neg[0]and z.sum()==pos[0]and np.array_equal(neg,reference[:,k,1])
  good=(neg>0)&np.isfinite(pos);rat=pos[good]/neg[good];d=rat-reference[good,k,0]/neg[good]
  if method=='P':
   assert abs(float(original[k]['observed'])-rat[0])<1e-12
   assert np.allclose(np.quantile(rat[1:],[.025,.975]),[float(original[k]['lo95']),float(original[k]['hi95'])])
  allres.append([method,int(active.sum()),*unique[k],len(set(a)),len(set(b)),len(z),z.sum(),sum(z==.5),rat[0],*np.quantile(rat[1:],[.025,.975]),d[0],*np.quantile(d[1:],[.025,.975]),len(rat)-1])
  for nm in sorted(set(s)):
   g=s==nm
   origin.append([method,*unique[k],nm,g.sum(),z[g].sum(),z[g].mean(),z[~g].mean()if not g.all()else ''])
table('17_target.csv',['train','eligible','left','right','scope','n_left','n_right','pairs','wins','ties','observed','lo95','hi95','difference','delta_lo95','delta_hi95','valid'],allres)
table('18_target_sites.csv',['train','left','right','scope','source','pairs','wins','rate','rate_excluding_test_source'],origin)
