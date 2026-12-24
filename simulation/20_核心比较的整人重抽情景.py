"""设计阶段的双向判别情景计算。独立运行，本地仅写合成统计量，不读取病例或真实 RNA。
Python 3.12，NumPy 2.3.5。脚本所在目录的上级/核验记录为输出处。
所有 q 均为人为设定的每个方向对新标本对作出正确比较的概率。
每个方向使用 3 个相互独立的连续输入作多数表决，适合检验可能不传递的两两规则。
另以每个方向只用 1 个连续输入作对照。无真实系数、无训练、无数据依赖选参。
"""
from pathlib import Path
import os, math, csv, time, sys
from statistics import NormalDist
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
import numpy as np
base=Path(__file__).resolve().parents[1]/'local'/'simulation'
base.mkdir(exist_ok=True,parents=True)
master=2026122220
B=10000
bsize=250
nd=NormalDist()
def shift(q,k):
    # 两组单位方差，某一特征方向正确的概率 r = Phi(delta/sqrt(2))。
    # 3 票至少 2 票指对的概率为 3 r² - 2 r³，1 票时直接用 r。
    assert k in (1,3)
    if k==3:
        lo,hi=0.,1.
        for _ in range(70):
            r=(lo+hi)/2
            if r*r*(3-2*r)<q: lo=r
            else: hi=r
        r=(lo+hi)/2
        assert abs(r*r*(3-2*r)-q)<1e-12
    else: r=q
    return math.sqrt(2)*nd.inv_cdf(r)
def generate(rng,n,m,qa,qp,k,rho,b):
    # 为同一标本模拟两组已定向的特征。P 原特征反号，使“指对仅P”与“指对仅A”在矩阵中同向计分。
    # rho 为两任务在同一病例内相应的已定向输入的相关，不是对数或结果之间的相关。
    u=rng.standard_normal((b,k,n+m))
    v=rho*u+math.sqrt(1-rho**2)*rng.standard_normal((b,k,n+m))
    u[:,:,:n]+=shift(qa,k)
    v[:,:,:n]+=shift(qp,k)
    def vote(x):
        return np.count_nonzero(x[:,:,:n,None] > x[:,:,None,n:],axis=1)>k//2
    return np.stack([vote(u),vote(v)],axis=1)
def weights(gen,n,m):
    a=gen.multinomial(n,[1/n]*n,size=B).astype('f')
    p=gen.multinomial(m,[1/m]*m,size=B).astype('f')
    w=(a[:,:,None]*p[:,None,:]).reshape(B,n*m)
    assert np.all(w.sum(1)==n*m) and n*m < 2**24
    return a,p,w
def trial(num,n,m,qa,qp,k,rho,reps):
    assert reps%bsize==0
    # 不同研究的标本独立。一个批次共用同一个整人重抽索引库，不同批次独立更新。
    # 同一研究内 A、P 共用抽样权重。核心只涉及 10 和 01 两组，其余两组对它无影响。
    rng=np.random.default_rng([master,num,1])
    bg=np.random.default_rng([master,num,2])
    records=[]
    for j in range(reps//bsize):
        z=generate(rng,n,m,qa,qp,k,rho,bsize)
        a,p,w=weights(bg,n,m)
        z2=z.reshape(bsize*2,n*m).astype('f')
        y=z2@w.T
        if j==0:
            direct=((a@z[0,0].astype('f'))*p).sum(1)
            assert np.array_equal(y[0],direct)
            assert np.array_equal(y[-1],((p@z[-1,1].T.astype('f'))*a).sum(1))
            assert z.shape==(bsize,2,n,m)
            assert (y.min()>=0) and (y.max()<=n*m)
        # 10,000 次重抽取每方向第 1.25 与 98.75 百分位，逐端取小。
        # 按整数成功次数做线性分位点，再除以 n*m。用分割代替完整排序。
        loc=[(B-1)*a for a in (.0125,.9875)]
        idx=[math.floor(t) for t in loc]
        f=[t-i for t,i in zip(loc,idx)]
        if j==0:
            true_ci=np.quantile(y[[0,1,-1]], [.0125,.9875],axis=-1,method='linear')/(n*m)
        y.partition([idx[0],idx[0]+1,idx[1],idx[1]+1],axis=-1)
        ci=np.stack([(y[:,i].astype(float)*(1-t)+y[:,i+1].astype(float)*t)/(n*m) for i,t in zip(idx,f)])
        if j==0: assert np.allclose(ci[:,[0,1,-1]],true_ci,rtol=0,atol=1e-7)
        lo,hi=ci.reshape(2,bsize,2)
        v=z.mean((2,3))
        joint=((lo>.5) & (hi>lo)).all(1)
        cover=((lo<=[qa,qp]) & (hi>=[qa,qp])).all(1)
        qcover=(lo.min(1)<=min(qa,qp))&(hi.min(1)>=min(qa,qp))
        records.append(np.column_stack([v,lo,hi,joint,cover,qcover,(hi<=lo).any(1)]))
        del a,p,w,y
    s=np.vstack(records); e=s[:,6];r=e.mean()
    # 按独立批次估算蒙特卡洛误差，涵盖批内共用重抽索引的影响。
    g=e.reshape(-1,bsize).mean(1)
    mcse=g.std(ddof=1)/math.sqrt(g.size)
    assert max(abs(s[:,0].mean()-qa),abs(s[:,1].mean()-qp))<.011
    ans=[num,n,m,k,rho,qa,qp,reps,B,*s[:,:2].mean(0),np.corrcoef(s[:,:2].T)[0,1],
         np.median(s[:,4]-s[:,2]),np.median(s[:,5]-s[:,3]),r,mcse,s[:,7].mean(),s[:,8].mean(),s[:,9].mean(),
         ((s[:,2]>.5)&(s[:,4]>s[:,2])).mean(),((s[:,3]>.5)&(s[:,5]>s[:,3])).mean()]
    return [round(float(x),7) if isinstance(x,(float,np.floating)) else x for x in ans]
def main():
    begin=time.perf_counter()
    configs=[(19,14,q,q,3,0.,10000) for q in (.5,.65,.70,.75,.80,.85)]
    configs+=[(19,14,.8,.65,3,0.,10000),(19,14,.90,.50,3,0.,10000)]
    configs+=[(19,14,q,q,3,rho,5000) for q in (.70,.80) for rho in (-.6,.6)]
    configs+=[(19,14,q,q,1,0.,5000) for q in (.50,.70,.80)]
    configs+=[(19*g,14*g,.70,.70,3,0.,5000) for g in [2,3]]
    head=['编号','仅A人数','仅P人数','每方向投票数','同例已定向输入相关','设定A一致率','设定P一致率','研究重复','每次重抽','模拟A均值','模拟P均值','两项估计的模拟相关','A区间宽度中位数','P区间宽度中位数','两方向下限均过0.5且不退化的比例','按批次的模拟标准误','两项区间同时覆盖率','Q区间覆盖率','至少一项区间退化比例','A单方向达标率','P单方向达标率']
    path=base/'20_核心比较的整人重抽情景.csv'
    temp=path.with_suffix('.part')
    print(sys.version.split()[0],np.__version__,master,flush=True)
    with temp.open('w',newline='',encoding='utf-8-sig') as h:
        w=csv.writer(h); w.writerow(head)
        for num,args in enumerate(configs,1):
            ans=trial(num,*args)
            assert len(head)==len(ans)
            w.writerow(ans);h.flush()
            print(ans[:8],ans[14:18],round(time.perf_counter()-begin,1),flush=True)
    if path.exists():
        if path.read_bytes()!=temp.read_bytes():raise RuntimeError('保留原有结果，请另存对照文件')
        temp.unlink()
    else:temp.replace(path)
if __name__=='__main__':main()
