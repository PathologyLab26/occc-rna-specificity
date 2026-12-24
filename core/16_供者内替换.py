"""批内抽取20个互斥条码。跨人参照保留其完整E，按人等权，删一人时从两端剔除。
抽稀按118项和其余项合并桶多元超几何抽样，边际分布等同在全基因上抽取。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tissue6 import *
pool=load(SC/'03_合格供者汇总输入.npz');rec=read(SC/'02_分组成分与核验.csv')
nm,W=locked();runs=100
def build(rng,key,inner):
    e=pool[key+'_e'];f=pool[key+'_f'];ne=60 if inner else 40
    assert len(e)>=ne and len(f)>=20
    outs=[]
    for i in range(runs):
        a=rng.choice(len(e),ne,replace=False)
        b=rng.choice(len(f),20,replace=False)
        assert len(np.unique(a))==ne and len(np.unique(b))==20
        out=[e[a[:20]].sum(0),e[a[20:40]].sum(0),f[b].sum(0)]
        if inner:out.append(e[a[40:60]].sum(0))
        outs.append(out)
    return np.array(outs)
def subsample(z,rng):
    rest=z[:,:,-1]-z[:,:,:-1].sum(-1)
    assert np.all(rest>=0)
    us=z.copy();us[:,:,-1]=rest
    den=z[:,:,-1].min(1)
    for i in range(runs):
        for j in range(4):
            us[i,j]=rng.multivariate_hypergeometric(us[i,j],int(den[i]),method='marginals')
    assert np.all(us.sum(2)==den[:,None])
    us[:,:,-1]=den[:,None];return us
def compare(a,r):
    # 按相对精度处理浮点舍入平局；同一输入的零不受影响。
    d=np.where(abs(a-r)<=1e-14*np.maximum(abs(a),abs(r)),0,np.sign(a-r))
    return vote(d@W.T)
def evalz(zz,mode,rate):
    y=zz[:,:,:-1]/zz[:,:,-1,None]
    e,ep,f,r=[y[:,j]for j in range(4)]
    low=(1-rate)*e+rate*ep;high=(1-rate)*e+rate*f
    use=np.ones(len(e),bool)
    if mode=='等118份额':
        use=(low.sum(1)>0)&(high.sum(1)>0)&(e.sum(1)>0)
        for mat in (low,high):mat[use]*=(e[use].sum(1)/mat[use].sum(1))[:,None]
    a=compare(e,r);b=compare(low,r);c=compare(high,r)
    assert rate or (np.array_equal(a,b)and np.array_equal(a,c))
    return a,b,c,use
lookup={r['样本']:r['供者']+'_'+r['部位']for r in rec}
rows=[];joint=[];person=[];drop=[];summary=[];raw={}
for scope in ['base','strict']:
    for side in ['跨供者','同一标本']:
        for source_name in ['Mori','Dropseq']:
            inner=side=='同一标本'
            if source_name=='Dropseq'and not inner:continue
            ids=sorted([r['样本']for r in rec if r['定义']==scope and r['来源']==source_name and r['同供者'if inner else '通过']=='1'])
            if not ids or (not inner and len(ids)<2):continue
            rng=np.random.default_rng(20261222);thin=np.random.default_rng(20261222)
            data={z:build(rng,scope+'_'+z,inner)for z in ids}
            block={}
            for z in ids:
                for z0 in ([z]if inner else ids):
                    if not inner and z0==z:continue
                    zz=data[z]if inner else np.concatenate((data[z],data[z0][:,:1]),1)
                    for mode in ['原计数','抽稀','等118份额']:
                        z1=subsample(zz,thin)if mode=='抽稀'else zz
                        for r in [0,.2,.5]:
                            a,b,c,ok=evalz(z1,mode,r)
                            raw['%s_%s_%s_%s_%s_%s'%(scope,side,z,z0,mode,r)]=np.column_stack([a,b,c,ok]).astype(np.int8)
                            for t,k in enumerate('AP'):
                                l=abs(a[ok,t]-b[ok,t]);h=abs(a[ok,t]-c[ok,t])
                                rate=np.array([np.mean(l)/2,np.mean(h)/2,(np.mean(h)-np.mean(l))/2])if ok.any()else np.full(3,np.nan)
                                block[z,z0,mode,r,k]=rate
                                rows.append([source_name,scope,side,lookup[z],lookup[z0],mode,r,k,int(ok.sum()),int(sum(l==2)),int(sum(l==1)),int(sum(h==2)),int(sum(h==1)),*rate])
            for mode,r,k in itertools.product(['原计数','抽稀','等118份额'],[0,.2,.5],'AP'):
                def means(mem):
                    g=[]
                    for z in mem:
                        chosen=[z]if inner else [f for f in mem if f!=z]
                        g.append(np.mean([block[z,q,mode,r,k]for q in chosen],0))
                    return np.array(g)
                real=means(ids);dims=[source_name,scope,side,mode,r,k]
                for z,q0 in zip(ids,real):person.append([*dims,lookup[z],1 if inner else len(ids)-1,*q0])
                if source_name=='Mori'and len(ids)>=3:
                    dels=[]
                    for z in ids:
                        keep=[u for u in ids if u!=z]
                        av=means(keep).mean(0) if len(keep)>=3 else [np.nan]*3
                        drop.append([*dims,lookup[z],len(keep),*av]);dels.append(av[2])
                    valid=np.asarray(dels)[np.isfinite(dels)]
                    summary.append([*dims,len(ids),*real.mean(0),int(sum(real[:,2]>0)),len(valid),min(valid)if len(valid)else None,max(valid)if len(valid)else None])
                    if mode=='原计数'and r==.2:print(scope,side,k,len(ids),real.mean(0).round(4),'删一',np.round([min(valid),max(valid)],3)if len(valid)else '-')
                elif mode=='原计数'and r==.2:print(source_name,scope,side,k,'仅逐份',real.round(3).tolist())
head=['研究','分组','参照','方式','替换份额','方向'];metric=['上皮替换变动','成纤维替换变动','额外变动']
tab(SC/'04_替换逐人逐参照.csv',['研究','分组','参照','供者','比较方','方式','替换份额','方向','轮数','上皮翻转','上皮平局变化','成纤维翻转','成纤维平局变化',*metric],rows)
tab(SC/'05_替换按供者汇总.csv',head+['供者','参照数',*metric],person)
tab(SC/'06_单核替换删一人.csv',head+['删除','剩余供者',*metric],drop)
tab(SC/'07_单核供者等权.csv',head+['供者数',*metric,'额外变动为正人数','有效删例数','删例最小','删例最大'],summary)
arrays(SC/'08_每轮方向.npz',**raw)
