"""从原十进制计数转有理数，精确处理全部根；不用有限步长扫参数。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tissue6 import *
from fractions import Fraction as F
import bisect
nm,W=locked();q=load(RG/'04_分区归一.npz');raw=js(RG/'05_分区原值高精度.json')
T=[F(x)for x in raw['total']];dd=[[F(x)/t for x,t in zip(z,T)]for z in raw['counts']]
e=list(zip(*dd))[0::2];f=list(zip(*dd))[1::2]
ref={(r['第一份'],r['第二份'],r['规则']):r for r in read(RG/'06_逐对方向.csv')if r['范围']=='16组'and r['条件']=='自身间质'}
tab0=[];sums=[];segments=[]
def direct(c,m,x):
    d=[int(y>0)-int(y<0)for y in [a+b*x for a,b in zip(c,m)]]
    return vote(W@np.array(d))
def intervals(c,m,lo,hi):
    roots=[-x/y if y else None for x,y in zip(c,m)]
    br=sorted({lo,hi,F(0),*[r for r in roots if r is not None and lo<r<hi]})
    points=[(x+y)/2 for x,y in zip(br[:-1],br[1:])]
    assert len(points)<=120
    sig=np.empty((len(points),len(c)),np.int8)
    for h,root in enumerate(roots):
        if root is None:sig[:,h]=int(c[h]>0)-int(c[h]<0)
        else:
            i=bisect.bisect_left(points,root);sgn=int(m[h]>0)-int(m[h]<0)
            sig[:i,h]=-sgn;sig[i:,h]=sgn
    z=vote(sig@W.T)
    for i in [0,len(z)//2,len(z)-1]:assert np.array_equal(direct(c,m,points[i]),z[i])
    return list(zip(br[:-1],br[1:],z))
def summary(segs,base,t,length):
    if not base:return None,None,None
    opp=[(a,b)for a,b,z in segs if z[t]==-base]
    pos=[a for a,b in opp if a>=0];neg=[-b for a,b in opp if b<=0]
    return (float(min(neg))if neg else None,float(min(pos))if pos else None,float(sum((b-a for a,b in opp),F(0))/length))
for i,j in itertools.combinations(range(len(e)),2):
    a=[x-y for x,y in zip(e[i],e[j])];b=[x-y for x,y in zip(f[i],f[j])]
    m=[u-x+v-y for u,x,v,y in zip(f[i],e[i],f[j],e[j])]
    for tag,c,slope,lo,hi,look in [('分配',[(4*x+y)/5 for x,y in zip(a,b)],m,-F(1,5),F(1,5),[-F(1,10),F(1,10)]),('共同',a,[y-x for x,y in zip(a,b)],F(0),F(1,2),[F(1,5),F(1,2)])]:
        seg=intervals(c,slope,lo,hi);base=direct(c,slope,0)
        one,two=[direct(c,slope,x) for x in look]
        zlo=direct(c,slope,lo);zhi=direct(c,slope,hi)
        ni,nj=q['ids'][i],q['ids'][j]
        for l,r,z in seg:segments.append([ni,nj,tag,float(l),float(r),*z])
        if tag=='分配':rev=intervals([-x for x in c],slope,lo,hi)
        for t,k in enumerate('AP'):
            z=ref[ni,nj,k];b0=base[t];neg,pos,frac=summary(seg,b0,t,hi-lo)
            if tag=='分配':
                assert [b0,one[t],two[t]]==[int(z[r])for r in ['均20','左10右30','左30右10']]
                assert summary(rev,-b0,t,hi-lo)==(pos,neg,frac)
            else:assert [b0,one[t]]==[int(z[r])for r in ['纯上皮','均20']]
            missed=int(b0*one[t]!=-1 and b0*two[t]!=-1 and frac>0)if b0 else None
            tab0.append([ni,nj,tag,k,len(seg),b0,one[t],two[t],zlo[t],zhi[t],neg,pos,frac,missed])
for title,ids in [('16组',list(q['ids'])),('卵巢13组',list(q['ids'][q['ov']]))]:
    for drop in ['全',*ids]:
        for tag,k in itertools.product(['分配','共同'],'AP'):
            sub=[r for r in tab0 if r[2]==tag and r[3]==k and r[0]in ids and r[1]in ids and drop not in r[:2]]
            assert len(sub)==math.comb(len(ids)-int(drop!='全'),2)
            elig=[r for r in sub if r[5]];z=np.array([r[12]for r in elig])
            row=[title,drop,tag,k,len(sub),len(sub)-len(elig),len(elig),sum(z>0),np.mean(z),np.median(z),sum(r[13]for r in elig)]
            sums.append(row)
            if drop=='全':print(title,tag,k,'有反转',row[7], '平均长度占比',round(row[8],4),'离散检查漏掉',row[10])
tab(RG/'11_两条路径逐对.csv',['编号1','编号2','路径','规则','分段数含原点','参照','分配负10或共同20','分配正10或共同50','左端','右端','负侧首次距离','正侧首次距离','总反向长度份额','两次固定检查未见但中间反转'],tab0)
tab(RG/'12_连续路径与删例.csv',['范围','删除','路径','规则','对数','参照平','有效对数','有反向区间','平均长度份额','长度份额中位','两次固定均漏'],sums)
tab(RG/'13_全体非零区间.csv',['编号1','编号2','路径','开区间左','开区间右','A','P'],segments)
