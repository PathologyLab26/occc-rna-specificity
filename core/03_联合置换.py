import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from ridge6 import *
check(DEV/'08_模型封存.json');check(IN/'08_开发输入指纹.json')
D=load(IN/'06_仅开发.npz');main=load(DEV/'05_开发规则.npz')['main']
B=blocks(D,np.ones(len(D['s']),bool),main)
m0,obs,cf=calc(B)
rng=np.random.default_rng(PERM);N=1000
sim=np.empty((N,)+obs.shape)
for i in range(N):
    perm={k:rng.permutation(len(r[1]))for k,r in B.items()}
    c,sim[i],_=calc(B,perm=perm)
    assert np.array_equal(c[:,:,:,0],m0[:,:,:,0])
    if (i+1)%200==0:print('完整重拟合',i+1,now())
assert np.all(np.isfinite(sim)==np.isfinite(obs))
results=[]
for s in range(len(B)+1):
    if s==len(B):a=mean_s(obs);b=mean_s(sim,axis=2);st='可算来源等权'
    else:a=obs[:,s];b=sim[:,:,s];st=list(B)[s]
    for t in [0,1]:
        for j,h in enumerate(['C0','C1','B','D','T','S']):
            if not np.isfinite(a[t,j]):continue
            x=b[:,t,j]
            results.append([st,'AP'[t],h,a[t,j],N,np.mean(x),*np.quantile(x,[.025,.5,.975]),int(sum(x>=a[t,j]-1e-14)),(1+sum(x>=a[t,j]-1e-14))/(N+1)])
arrays(DEV/'09_千轮联合置换.npz',sim=sim,obs=obs,source=list(B),h=['C0','C1','B','D','T','S'])
tab(DEV/'10_开发置换核验.csv',['来源','方向','指标','观察','轮数','均值','P2.5','中位','P97.5','不低于观察轮数','含观察单侧比例'],results)
print('等权置换均值',mean_s(sim,axis=2).mean(0).round(4))
