"""读取固定系数、匿名表达和完整性校验文件。无任何标签、比例、测序深度入口。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
check(DEV/'08_模型封存.json');check(IN/'12_表达指纹.json')
W=load(DEV/'05_开发规则.npz');z=load(IN/'09_匿名外部RNA.npz')
assert list(W['nm'])==list(z['nm']) and set(z)=={'nm','s92','r29'}
w=W['w'];names=W['names']
for title,n,ab in [('s92',92,'S'),('r29',29,'R')]:
    x=z[title];i,j=pairidx(n);assert len(i)==(4186 if n==92 else 406)and x.shape==(n,w.shape[-1])
    d=np.sign(x[i]-x[j]);m=(w.reshape(-1,d.shape[1])@d.T).reshape(len(w),2,-1)
    v=vote(m);assert np.isfinite(m).all()
    assert np.array_equal(v,-vote((w.reshape(-1,d.shape[1])@(-d.T)).reshape(v.shape)))
    assert np.array_equal(v[0],vote(w[0][:,W['main']]@d[:,W['main']].T))
    print(title,len(i),len(names),np.sum(v[0]==0,axis=1),'min(abs)',np.min(abs(m[0]),axis=1))
    arrays(BL/(title+'_all.npz'),i=i,j=j,names=names,v=v,margin=m)
    tab(BL/(title+'_main.csv'),['标本1','标本2','A方向','P方向','A内积','P内积'],[[ab+str(a+1).zfill(3),ab+str(b+1).zfill(3),*v[0,:,c],*m[0,:,c]]for c,(a,b)in enumerate(zip(i,j))])
seal(BL/'00_两队列预测封存.json',[J/'05_仅RNA预测.py',DEV/'08_模型封存.json',IN/'12_表达指纹.json',*BL.glob('*_all.npz'),*BL.glob('*_main.csv')],'仅基于 RNA，两个场景各 212 套双向规则全部封存。+1 选第一份，−1 选第二份，0 平局。')
print(now(),digest(BL/'00_两队列预测封存.json'))
