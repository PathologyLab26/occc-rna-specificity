import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from region6 import *
gn,W=locked()
ds={c:block(c) for c in OC}
zone_outputs('实测Z',{c:(b,bm(b)[:,0])for c,b in ds.items()},MOL)
# 同一对上同时枚举两项缺失的九种方向。两个方向不能各取最有利的假设。
miss=['ESR2','GNAS'];known=[x for x in gn if x not in miss]
kv=[gn.index(x)for x in known];mis=[gn.index(x)for x in miss]
p=np.array(list(itertools.product([-1,0,1],repeat=2)))
out=[];summary=[];validation=[]
def record(c,d,true,ij):
    val=vote((d@W[:,kv].T)[:,None,:]+(p@W[:,mis].T)[None,:,:])
    fixed=(val==val[:,0:1,:]).all(1)
    if true is not None:
        ok=np.any(np.all(val==true[:,None,:],axis=2),axis=1)
        assert np.all(ok)and np.all(val[:,0,:][fixed]==true[fixed])
    for k,(r,m)in enumerate(ij):
        a,b=fixed[k]
        out.append([c,r,m,int(a),int(b),int(np.any(val[k]==0)),len(set(map(tuple,val[k]))),' '.join('/'.join(map(str,t))for t in val[k]),'已核'if true is not None else '无完整参照'])
    a,b=fixed.T;n=len(a)
    num=[sum(a&b),sum(a&~b),sum(~a&b),sum(~a&~b)]
    assert sum(num)==n
    summary.append([c,n,*num,*[i/n for i in num],np.any(val==0,axis=(1,2)).sum(),n if true is not None else None])
    print(c,n,[int(q) for q in num])
for c in OC:
    b=ds[c];ref=b['res'];assert sum(ref)>=2
    d=b['x'][~ref]*b['tot'][ref].sum()-b['x'][ref].sum(0)*b['tot'][~ref,None]
    sig=np.sign(d);nm=b['nm'].tolist()
    true=vote(bind(sig,nm,gn)@W.T)if c in MO else None
    record(c,bind(sig,nm,known),true,b['coord'][~ref])
# 追加检查：主外部和复发两批已封存表达，选择不按标签筛的全部无序对。
raw=load(IN/'09_匿名外部RNA.npz');nm=raw['nm'].tolist()
for c in ['s92','r29']:
    a=raw[c];i,j=pairidx(len(a));d=np.sign(a[i]-a[j])
    pred=load(BL/(c+'_all.npz'))['v'][0].T
    record(c,bind(d,nm,known),pred,np.stack([i+1,j+1],axis=1))
tab(MOL/'08_两项九种联合判断.csv',['标本','行或首例','列或次例','A可定','P可定','可平','不同联合数','ESR2后GNAS各按负零正枚举_A斜杠P','完整核查'],out)
tab(MOL/'09_缺项限度.csv',['标本','块或对数','均可定','仅A','仅P','均不可定','均可定比例','仅A比例','仅P比例','均不可定比例','含平局可能','通过完整遮盖核验数'],summary)
