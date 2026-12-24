"""固定网格参照，先独立在各切片内分区。单独记录高组到低组的比较和成分混合。"""
from spatial6 import *
def splits(b,ranked):
    elig=np.where(~b['res'])[0]
    ordered=elig[np.argsort(ranked[elig],kind='stable')]
    n=len(ordered)//3;assert n>0 and np.isfinite(ranked).all()
    low=ordered[:n];high=ordered[-n:]
    if ranked[ordered[n]]==ranked[ordered[n-1]]:low=low[ranked[low]<ranked[ordered[n]]]
    if ranked[ordered[-n]]==ranked[ordered[-n-1]]:high=high[ranked[high]>ranked[ordered[-n]]]
    assert not set(low)&set(high)
    return np.where(b['res'])[0],low,high
def simple_zones(c,b,ranked,kind):
    ref,lo,hi=splits(b,ranked);x=bm(b);nm=b['nm'].tolist()
    h1=np.mean(x[hi,3])>np.mean(x[lo,3]);h2=np.mean(x[hi,4])<np.mean(x[lo,4])
    n=min(len(hi)//2,len(lo));allow=len(ref)>=2 and n>=2 and h1 and h2 and c in MO
    u=np.array(['参照'if r in ref else '低'if r in lo else '高'if r in hi else '中间'for r in range(len(x))])
    supp=np.log1p(bind(b['x'],nm,EN+IM)*1e4/b['tot'][:,None])
    extra=np.column_stack([x,supp,b['tot'],b['spots'],b['tot']/b['spots']])
    summary=[c,kind,len(b['coord']),len(ref),len(lo),len(hi),n,int(h1),int(h2),int(allow)]
    dist=[[c,kind,h,len(sel),*np.mean(extra[sel],axis=0)] for sel,h in [(lo,'低'),(hi,'高'),(ref,'参照')]]
    det=[[c,kind,*ij,u[j],ranked[j],*extra[j]]for j,ij in enumerate(b['coord'])]
    ro=[[c,kind,'全块',len(ranked),*[rho(ranked,q)for q in extra.T]]]
    return summary,dist,det,ro,(ref,lo,hi,n)
def mixzones(c,b,zones,kind):
    rng=np.random.default_rng(20261222);nm,W=locked();ref,lo,hi,n=zones
    # 合并每批后按所有测得基因总计数归一。
    y=bind(b['x'],b['nm'].tolist(),nm);t=b['tot']
    def mol(ix):return y[ix].sum(0)/t[ix].sum()
    rc=mol(ref)
    def classify(v):
        sig=np.where(abs(v-rc)<=1e-14*np.maximum(v,rc),0,np.sign(v-rc))
        return vote(W@sig)
    runs=[];sel=[]
    for i in range(100):
        h=rng.choice(hi,n*2,replace=False);l=rng.choice(lo,n,replace=False)
        assert not set(h)&set(ref)and not set(l)&set(ref)
        a,d,f=[mol(k)for k in (h[:n],h[n:],l)]
        sel.append([c,kind,i+1,*[' '.join(str(u+1)for u in k)for k in (h[:n],h[n:],l)]])
        y0=classify(a)
        runs.append([y0,classify(d),classify(f),classify(.8*a+.2*d),classify(.8*a+.2*f)])
    r=np.array(runs);logs=[]
    for mode,j in [('完整换区',1),('20%部分替换',3)]:
        for t,k in enumerate('AP'):
            a,d,f=r[:,0,t],r[:,j,t],r[:,j+1,t]
            hh=abs(a-d);ll=abs(a-f)
            logs.append([c,kind,mode,k,n,len(r),sum(hh==2),sum(hh==1),sum(ll==2),sum(ll==1),hh.mean()/2,ll.mean()/2,(ll.mean()-hh.mean())/2])
    return logs,sel,r
def zone_outputs(label,group,dest):
    stats=[];dis=[];det=[];rho0=[];res=[];sall=[];zall={}
    for c,(b,ranked)in group.items():
        assert np.array_equal(b['nm'][:118],np.array(locked()[0])) if c in MO else True
        row,dist,details,ro,ix=simple_zones(c,b,ranked,label)
        stats.append(row);dis+=dist;det+=details;rho0+=ro
        if row[-1]:
            out,sel,rr=mixzones(c,b,ix,label)
            res+=out;sall+=sel;zall[c]=rr
        print(row)
    h=labels+EN+IM+['块总计数','点数','每点平均计数']
    tab(dest/'01_区域资格.csv',['切片','排序','块','参照','低','高','每批','上皮复核','成纤维复核','可作替换'],stats)
    tab(dest/'02_块内数据.csv',['切片','排序','网格行','网格列','区','排序值',*h],det)
    tab(dest/'03_分区均值.csv',['切片','排序','组','块数',*h],dis)
    tab(dest/'04_块间秩相关.csv',['切片','排序','范围','块数',*h],rho0)
    tab(dest/'05_逐片替换.csv',['切片','排序','方式','规则','每批块','轮次','换高翻转','换高平局改变','换低翻转','换低平局改变','换高变动','换低变动','额外变动'],res)
    tab(dest/'06_分轮入选块.csv',['切片','排序','轮次','首批高','另批高','低'],sall)
    if zall:arrays(dest/'07_每轮判断.npz',**zall)
    print('完整换区',[(r[0],r[3],round(r[-1],3))for r in res if r[2]=='完整换区'])
