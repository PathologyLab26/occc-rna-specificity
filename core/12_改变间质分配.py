"""先做两种不均衡份额和共同间质，再按编号重排。无 DNA 评分。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tissue6 import *
genes,W=locked();q=load(RG/'04_分区归一.npz')
assert q['genes'].tolist()==genes
def votes(z):
    return vote(np.sign(z.reshape(-1,len(genes)))@W.T).reshape(z.shape[:-1]+(2,))
def change(e,f,i,j):
    fi=f[...,i,:];fj=f[...,j,:];a=e[i]-e[j];b=fi-fj
    base=4*a+b;slope=(fi-e[i])+(fj-e[j])
    # 比例放大10倍，消除0.1的浮点表示影响。独立有理数核验另见13。
    m=votes(base);lo=votes(2*base-slope);hi=votes(2*base+slope)
    return m,lo,hi,(abs(lo-m)+abs(hi-m))/4
log=[];pairs=[];res=[];perms=[];stored={}
for title,sel in [('16组',np.ones(len(q['ids']),bool)),('卵巢13组',q['ov'])]:
    inds=np.where(sel)[0]
    for drop in [-1,*inds]:
        kn=inds[inds!=drop];e=q['E'][kn];f=q['F'][kn];ids=q['ids'][kn];n=len(kn)
        i,j=pairidx(n);N=len(i)
        s='全'if drop<0 else q['ids'][drop]
        fm=np.broadcast_to(f.mean(0),f.shape)
        pure=votes(e[i]-e[j])
        for cname,ft in [('自身间质',f),('共同间质',fm),('自体上皮',e)]:
            b,a,c,z=change(e,ft,i,j)
            if cname=='共同间质':assert np.array_equal(b,pure)
            if cname=='自体上皮':assert not np.any(z) and np.array_equal(b,pure)
            if drop<0:
                for r in range(N):
                    for t,k in enumerate('AP'):
                        pairs.append([title,cname,ids[i[r]],ids[j[r]],k,pure[r,t],b[r,t],a[r,t],c[r,t],z[r,t]])
            for t,k in enumerate('AP'):
                def cnt(v):return [np.sum(abs(v[:,t]-b[:,t])==h)for h in(2,1,0)]
                u=b[:,t];rr=pure[:,t]
                log.append([title,s,cname,k,n,N,*cnt(a),*cnt(c),np.mean(z[:,t]),np.sum(b[:,t]==0),np.sum(rr*u==-1),np.sum(abs(rr-u)==1)])
            if cname=='自身间质':observed=z.mean(0)
        rng=np.random.default_rng(2026122221)
        pp=np.stack([rng.permutation(n)for _ in range(1000)])
        v=np.concatenate([change(e,f[pp[l:l+20]],i,j)[-1].mean(1)for l in range(0,1000,20)])
        assert v.shape==(1000,2)
        stored[title+'_'+s]=v
        for t,k in enumerate('AP'):
            arr=v[:,t]
            perms.append([title,s,k,N,observed[t],*np.quantile(arr,[0,.025,.5,.975,1]),np.mean(arr),int(np.sum(arr>=observed[t]-1e-14)),len(arr),observed[t]-np.mean(arr)])
            if drop<0:print(title,k,'实测对应',round(observed[t],4),'重排中位数',round(np.median(arr),4))
    for name in ('自身间质','共同间质','自体上皮'):
        for k in 'AP':
            a=[r for r in log if r[0]==title and r[2:4]==[name,k]]
            u=[r[12]for r in a[1:]];res.append([title,name,k,*a[0][4:],min(u),max(u)])
tab(RG/'06_逐对方向.csv',['范围','条件','第一份','第二份','规则','纯上皮','均20','左10右30','左30右10','平均变动'],pairs)
head=['肿瘤编号数','对数','左10翻转','左10进出平','左10不变','左30翻转','左30进出平','左30不变','平均变动','均20平局','纯上皮至均20翻转','纯上皮至均20进出平']
tab(RG/'07_两种安排与删例.csv',['范围','删除','条件','规则',*head],log)
tab(RG/'08_不均衡分配汇总.csv',['范围','条件','规则',*head,'删编号最小','删编号最大'],res)
tab(RG/'09_重排与删例.csv',['范围','删除','规则','对数','原配','重排最小','P2.5','中位','P97.5','最大','均值','不低于原配次数','重排数','原配减重排均值'],perms)
arrays(RG/'10_重排分布.npz',**stored)
