"""Out-of-source discrimination of the literal 12-substitution record.
Never train for a hotspot outcome. Resample whole patients within sources;
rebuild the original P rule from other sources on every replicate."""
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
vote=np.zeros(len(i0))
accum=np.zeros((len(rep),len(pieces),2))
filt=np.zeros(len(i0),int)
for src0 in ssites:
 test=np.flatnonzero(sources[i0]==src0);filt[test]+=1
 if not len(test):continue
 train=sources!=src0
 p0,q0=np.where((sources[:,None]==sources[None,:])&(train&(y[:,1]==1))[:,None]&(y[:,1]==0)[None,:])
 assert set(p0).isdisjoint(i0[test])and set(q0).isdisjoint(j0[test])
 assert np.all(train[p0]&train[q0])and not np.any(train[i0[test]]|train[j0[test]])
 va=np.sign(dev_x[p0]-dev_x[q0])
 den=np.array([float(sizes[b])for b in sources[p0]])
 assert all(np.all(rep[:,sources==g].sum(1)==sizes[g])for g in ssites)
 def solve(n):
  w=rep[n,p0]*rep[n,q0]/den;take=w>0
  mat=va[take];w=w[take];w/=w.sum()
  gram=(mat.T*w)@mat;gram.flat[::119]+=1.
  coef=np.linalg.solve(gram,w@mat)
  if n==0:assert np.max(abs(fit(train)[1]-coef))<1e-12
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
 print('excluding',src0,len(test),round(time.monotonic()-now,2),flush=True)
assert np.all(filt==1)
rows_out=[];source_out=[];subset_out=[]
for k,(l,h)in enumerate(zip(offsets[:-1],offsets[1:])):
 a=i0[l:h];b=j0[l:h];s=sources[a];z=vote[l:h]
 pos,neg=accum[:,k].T
 assert len(a)==neg[0]and z.sum()==pos[0]
 keep0=neg>0;rat=pos[keep0]/neg[keep0]
 src=sorted(set(s));freq=Counter(s);high=max(freq,key=freq.get)
 others=[]
 for nm in src:
  p=s==nm
  sub=z[~p].mean()if not p.all()else ''
  source_out.append([*unique[k],nm,len(set(a[p])),len(set(b[p])),p.sum(),z[p].sum(),z[p].mean(),sub])
  if not p.all():others.append(sub)
 for ag in [0,1]:
  f=y[a,0]==ag
  subset_out.append([*unique[k],ag,len(set(a[f])),len(set(b[f])),len(set(s[f])),f.sum(),z[f].sum(),z[f].mean()if f.any()else ''])
 rows_out.append([*unique[k],len(set(a)),len(set(b)),len(src),len(z),z.sum(),sum(z==.5),rat[0],*np.quantile(rat[1:],[.025,.975]),len(rat)-1,high,freq[high],min(others)if others else '',max(others)if others else ''])
table('11_holdout.csv',['left','right','scope','n_left','n_right','sources','pairs','wins_half_ties','ties','observed','lo95','hi95','valid','largest_source','largest_pairs','min_drop_source','max_drop_source'],rows_out)
table('12_holdout_source.csv',['left','right','scope','source','n_left','n_right','pairs','wins','observed','without_test_source'],source_out)
table('13_holdout_A.csv',['left','right','scope','A','n_left','n_right','sources','pairs','wins','observed'],subset_out)
