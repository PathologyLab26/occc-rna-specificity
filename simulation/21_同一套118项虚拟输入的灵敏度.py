"""同一批118个合成连续输入的两种固定比较规则，判断按人重抽结果对模拟假设是否敏感。
依赖同目录20号脚本。无真实表达、权重、编号或标签文件。仅给主要二组比较的条件检出率。
"""
from pathlib import Path
import sys,importlib.util
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("sim20",here/"20_核心比较的整人重抽情景.py")
s=importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)
s.master=2026122221
from functools import lru_cache
from math import sqrt,comb,erfc
import csv,numpy as np,time
base=s.base
L=59
r=.35
counts=np.arange(L+1)
zsign=2*counts-L
coef=np.array([comb(L,int(c)) for c in counts],float)
@lru_cache(None)
def nodes(k):
    nodes,weights=np.polynomial.hermite.hermgauss(k)
    return nodes*sqrt(2),weights/sqrt(np.pi)
def mass(delta,r,k):
    # 两份虚构标本的表达高低投票，跨标本相互独立，同份标本内同一块共享正态成分。
    # 给定两份标本的共享成分差，块内正确票数服从二项分布。
    z,w=nodes(k)
    x=(delta+sqrt(2*r)*z)/sqrt(2*(1-r))
    p=np.array([.5*erfc(-t/sqrt(2)) for t in x])[:,None]
    out=w@(coef*(p**counts)*(1-p)**(L-counts))
    assert abs(out.sum()-1)<1e-10
    return out
def agree(delta,r,c,k):
    prob=mass(delta,r,k)
    d=zsign[:,None]+c*zsign[None,:]
    assert np.all(d!=0)
    return float(prob@((d>0).astype(float)@prob))
@lru_cache(None)
def calibrate(q,c):
    a,b=0.,4.
    for _ in range(49):
        mid=(a+b)*.5
        if agree(mid,r,c,260)>q:b=mid
        else:a=mid
    v=agree(mid,r,c,210)
    assert abs(q-v)<2e-6,(q,c,v,mid)
    return mid,v
def generate118(rng,n,m,qa,qp,k,rho,b):
    # 参数 rho 借位存有效权重 c，不代表输入相关。两块均有59个特征。
    assert k==118 and qa==qp
    c=rho
    delta,_=calibrate(qa,c)
    def block():
        x=sqrt(r)*rng.standard_normal((b,n+m,1))+sqrt(1-r)*rng.standard_normal((b,n+m,L))
        x[:,:n]+=delta
        return 2*np.count_nonzero(x[:,:n,None,:]>x[:,None,n:,:],axis=3)-L
    u,v=block(),block()
    # P 按正确方向反号后对齐。每个方向的同一对标本均按各自目标判对计 1。
    return np.stack([u+c*v>0,c*u+v>0],axis=1)
s.generate=generate118
if __name__=='__main__':
    start=time.perf_counter()
    head=['编号','仅A人数','仅P人数','合成输入数','另一块权重c','设定A一致率','设定P一致率','研究重复','每次重抽','模拟A均值','模拟P均值','两项估计的模拟相关','A区间宽度中位数','P区间宽度中位数','两方向下限均过0.5且不退化的比例','按批次的模拟标准误','两项区间同时覆盖率','Q区间覆盖率','至少一项区间退化比例','A单方向达标率','P单方向达标率','同块内相关','模拟均值差','独立积分复核概率']
    f=base/'21_同一套118项虚拟输入的灵敏度.csv';t=f.with_suffix('.part')
    pairs=[(1,q,c)for q in (.70,.80)for c in (-.25,.25)]
    pairs+=[(g,.70,c)for g in (2,3) for c in (-.25,.25)]
    with t.open('w',newline='',encoding='utf-8-sig')as h:
        writer=csv.writer(h);writer.writerow(head)
        for i,(g,q,c)in enumerate(pairs,1):
            d,qc=calibrate(q,c)
            vals=s.trial(i,g*19,g*14,q,q,118,c,5000)+[r,round(d,9),round(qc,9)]
            assert len(vals)==len(head)
            writer.writerow(vals);h.flush()
            print(vals[:8],vals[11:18],vals[-3:],round(time.perf_counter()-start,1),flush=True)
    if f.exists():
        if f.read_bytes()!=t.read_bytes(): raise RuntimeError('请另存，勿覆盖')
        t.unlink()
    else:t.replace(f)
