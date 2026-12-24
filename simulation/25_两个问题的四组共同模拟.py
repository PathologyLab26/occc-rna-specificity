# -*- coding: utf-8 -*-
from pathlib import Path
import csv,json,sys,io,hashlib,math
sys.dont_write_bytecode=True
scripts=Path(__file__).resolve().parent
folder=scripts.parent
result=folder/'local'/'simulation'
pjt=folder.parent

def save(name,head,rows):
 out=io.StringIO(newline='')
 w=csv.writer(out)
 w.writerow(head)
 for r in rows:
  assert len(r)==len(head),(head,r)
  w.writerow(r)
 write_new(name,out.getvalue().encode('utf-8-sig'))
def read(name):
 with (result/name).open('r',encoding='utf-8-sig',newline='')as f:
  return list(csv.DictReader(f))
def write_new(name,content):
 f=result/name
 if not f.exists(): f.write_bytes(content)
 if f.read_bytes()!=content:raise RuntimeError('已有内容与复算版本不同，请另存核对，原内容保留。'+str(f))
def note(name,lines):
 s='2026-12-22　OCCC 判别研究加强版 V4。设计阶段核验。\n'+'\n'.join(lines)+'\n'
 write_new(name,s.encode('utf8'))
 print(s[:970])

# 外部样本量的设计情景，严格不读任何真实病例、表达、开发权重。两条固定规则共用 118 个虚构输入。
import os,importlib.util,time
os.environ['OPENBLAS_NUM_THREADS']='4';os.environ['OMP_NUM_THREADS']='4'
import numpy as np
name=scripts/'21_同一套118项虚拟输入的灵敏度.py'
spec=importlib.util.spec_from_file_location('syn21',name)
v=importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
N=(29,19,14,30)
L=v.L;r=v.r
B=10000;M=250;R=5000;seed=2026122225
# 00,10,01,11。S 为固定伙伴两层的等权均值，Q 为仅两种单独记录组的较低任务一致率。
def win(d,e,c,k):
 p1=v.mass(d,r,k);p2=v.mass(e,r,k)
 h=v.zsign[:,None]+c*v.zsign[None,:]
 assert (h!=0).all()
 return float(p1@((h>0).astype(float)@p2))
def cal(s,q,c):
 # A块对A的均值位移为d，对P为m，P块镜像。Q的单向值只依赖d-m。
 e=v.calibrate(q,-c)[0]
 lo,hi=-1.5,4.
 assert win(lo,lo-e,c,260)<s<win(hi,hi-e,c,260)
 for _ in range(48):
  mid=(lo+hi)/2
  if win(mid,mid-e,c,260)>s:hi=mid
  else:lo=mid
 d=(lo+hi)/2;m=d-e
 assert abs(win(d,m,c,210)-s)<2e-6 and abs(win(e,-e,c,210)-q)<2e-6
 return d,m
def box(y,sizes):
 # 输入为未除以分母的整数。float32只存远小于2**24的整数，百分位结果用float64。
 assert y.shape==(M,4,B)
 pos=np.array([.0125,.9875])*(B-1);i=pos.astype(int);g=pos-i
 check=np.quantile(y[:2], [.0125,.9875],axis=-1,method='linear')
 y.partition([i[0],i[0]+1,i[1],i[1]+1],axis=-1)
 ci=np.stack([y[:,:,j].astype(float)*(1-h)+y[:,:,j+1].astype(float)*h for j,h in zip(i,g)])
 assert np.allclose(ci[:,:2],check,rtol=0,atol=1e-6)
 return ci/sizes
def scenario(num,s,q,c):
 d,m=cal(s,q,c)
 dat=np.random.default_rng([seed,num,0]);bt=np.random.default_rng([seed,num,1])
 collect=[];mean=[]
 # pA=样本仅A组，pP=样本仅P组；使用统一顺序对齐标本。
 for t in range(R//M):
  W=[bt.multinomial(n,[1/n]*n,size=B).astype('f')for n in N]
  feats=[]
  for n,u,w in zip(N,[0,d,m,d+m],[0,m,d,d+m]):
   X=math.sqrt(r)*dat.normal(size=(M,n,2,1))+math.sqrt(1-r)*dat.normal(size=(M,n,2,L))
   X+=np.array([u,w])[None,None,:,None]
   feats.append(X)
  def block(i,j,two=False,target=0):
   x,y=feats[i],feats[j]
   votes=2*np.count_nonzero(x[:,:,None,:,:]>y[:,None,:,:,:],axis=4)-L
   u=votes[:,:,:,0];v0=votes[:,:,:,1]
   if two:return u+c*v0>0,v0+c*u<0
   return u+c*v0>0 if target==0 else v0+c*u>0
  def boot(z,i,j):
   w=(W[i][:,:,None]*W[j][:,None,:]).reshape(B,N[i]*N[j])
   a=z.reshape(M,-1).astype('f')@w.T
   assert np.array_equal(a[0],((W[i]@z[0].astype('f'))*W[j]).sum(1))
   return a
  # 固定伙伴的两个背景互不重用标本；两个任务和Q之间则必须保留相同的标本重抽权重。
  y=np.empty((M,4,B),'f')
  hist=[]
  sizes=[]
  for k,(i,j,h,g) in enumerate([(1,0,3,2),(2,0,3,1)]):
   f=block(i,j,target=k);l=block(h,g,target=k)
   a,b=N[i]*N[j],N[h]*N[g]
   hist.extend([f.mean((1,2)),l.mean((1,2))])
   sizes.append(2*a*b)
   y[:,k]=boot(f,i,j)*b+boot(l,h,g)*a
  u,w=block(1,2,two=True)
  for i,vv in enumerate([u,w]):
   y[:,2+i]=boot(vv,1,2);sizes.append(N[1]*N[2])
   hist.append(vv.mean((1,2)))
  assert max(sizes)<2**24
  lo,hi=box(y,np.array(sizes,float))
  hh=np.array(hist).T;mean.append(hh.mean(0))
  ok=(lo>.5)&(hi>lo)
  L1=ok[:,:2].all(1)
  L2=ok[:,2:].all(1)
  same=L1&L2
  allpos=(hh[:,:4]>.5).all(1)
  truth=np.array([s,s,q,q])
  cover=(lo<=truth+1e-12)&(hi>=truth-1e-12)
  collect.append(np.column_stack([L1,L2,same,same&allpos,hi-lo,cover[:,:2].all(1),cover[:,2:].all(1),(hi==lo).any(1)]))
  del y,W,feats,X
 C=np.vstack(collect)
 avg=np.array(mean).mean(0)
 assert np.abs(avg-np.array([s]*4+[q]*2)).max()<.009
 rates=C[:,:4].mean(0)
 assert rates[2]<=min(rates[0],rates[1])and rates[3]<=rates[2]
 se=C[:,:4].reshape(-1,M,4).mean(1).std(0,ddof=1)/math.sqrt(R//M)
 return [num,s,q,c,R,B,*[round(float(z),7)for z in [d,m,*avg,*rates,*se,*np.median(C[:,4:8],axis=0),*C[:,8:].mean(0)]]]
def main():
 head=['情景','固定背景每方向设定S','单独组每方向设定C','另一表达组权重','外部重复','整例重抽次数','目标组位移','伙伴组位移','A0均值','A1均值','P0均值','P1均值','单独A均值','单独P均值','固定背景两方向过线比例','单独组两方向过线比例','前两项都过线比例','并且四层点估计均过半比例','仅S模拟标准误','仅33例模拟标准误','同时模拟标准误','加四层模拟标准误','A等权区间宽中位数','P等权区间宽中位数','仅A互比区间宽中位数','仅P互比区间宽中位数','S两项同时覆盖','单独组两项同时覆盖','任一区间退化比例']
 settings=[(s,q,c) for s,q in [(.70,.70),(.80,.80),(.70,.50),(.80,.65),(.50,.50)]for c in [-.25,.25]]
 results=[];start=time.perf_counter()
 print('模拟启动',np.__version__,R,B,flush=True)
 for num,(s,q,c)in enumerate(settings,1):
  row=scenario(num,s,q,c)
  assert len(head)==len(row)
  results.append(row)
  print(num,s,q,c,row[14:18],row[22:26],round(time.perf_counter()-start,2),flush=True)
 save('25_四组共同模拟与判别精度.csv',head,results)
 note('25_模拟条件和适用范围.txt',['NumPy '+np.__version__+'，种子 2026122225。每个任务比较相同的 118 个虚构输入。两组各59项，块内相关0.35，两个块独立，组数29、19、14、30，固定规则非真实训练。','每情景5000次独立虚拟队列，按250次一批复用整例重抽索引。每次10000次重抽。两项任务、四个分层与单独组互比共用整例重抽权重。模拟误差按批次波动估计。','每层过线定义为该层两个方向的97.5%百分位区间下限均大于0.5，且区间非退化。联合列另核对四个固定背景点估计是否均高于0.5。未要求置换参照、质控及稳健性全通过。','重复列估计抽样精度，不能视作真实模型表现、所有方案的保证功效或投稿概率。S与单独两组回答不同问题。'])
if __name__=='__main__':main()
