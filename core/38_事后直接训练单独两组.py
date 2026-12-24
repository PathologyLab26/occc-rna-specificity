"""Post hoc fixed-task control. This reads no external DNA. No model selection."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
from ridge6 import blocks,suff,beta
POST=X/'12_事后直接比较对照';plan=PRO
check(IN/'08_开发输入指纹.json');check(DEV/'08_模型封存.json');check(IN/'12_表达指纹.json')
dev=load(IN/'06_仅开发.npz');rules=load(DEV/'05_开发规则.npz');e=load(IN/'09_匿名外部RNA.npz')
M=rules['main'];sel=dev['y'].sum(axis=1)==1
assert M.sum()==118 and sel.sum()==72
assert np.array_equal(dev['nm'],rules['nm'])and np.array_equal(e['nm'],dev['nm'])
D=blocks(dev,sel,M);st={s:suff(d,y,0)for s,(d,y,idx)in D.items()}
assert sum(v is not None for v in st.values())==6
def rebuild(omit=None):
    # Independent row-wise construction of an augmented least-squares problem.
    rows=[];w=[];s=dev['s'];target=dev['y'][:,0];Xv=dev['x'][:,M].astype(float)
    for key in sorted(set(s)):
        if key==omit:continue
        left=np.where((s==key)&sel&(target==1))[0];right=np.where((s==key)&sel&(target==0))[0]
        for i in left:
            for j in right:
                rows.append((Xv[i]>Xv[j]).astype(float)-(Xv[i]<Xv[j]).astype(float));w.append(1./(len(left)+len(right)))
    root=np.sqrt(np.array(w)/sum(w))
    z=np.vstack([root[:,None]*np.array(rows),np.eye(118)])
    rhs=np.r_[root,np.zeros(118)]
    return np.linalg.lstsq(z,rhs,rcond=None)[0]
rows=[];err=[]
for k,(d,y,ix)in D.items():
    b,weights=beta(st,118,hold=k)
    assert all(u[0]!=k for u in weights)
    assert not np.intersect1d(ix,np.concatenate([D[u[0]][2]for u in weights])).size
    err.append(max(abs(rebuild(k)-b)))
    u=vote(d[y[:,0]==1][:,y[:,1]==1].reshape(-1,118)@b)
    m,n=y.sum(0)
    rows.append([k,m,n,len(u),int((u==1).sum()),int((u==0).sum()),int((u==-1).sum()),.5+.5*u.mean()if len(u)else None])
tab(POST/'01_按来源留出.csv',['来源','仅A','仅P','可作对数','对','平','错','一致率'],rows)
assert sum(r[3]for r in rows)==367
beta0,ws=beta(st,118);beta1,ws1=beta(st,118,hold='COEUR')
for k,b in [(None,beta0),('COEUR',beta1)]:err.append(max(abs(rebuild(k)-b)))
assert max(err)<1e-12
tab(POST/'02_来源训练贡献.csv',['训练方案','来源','仅A','仅P','对数','权重'],[[tag,*w]for tag,lst in (('全来源',ws),('去掉COEUR',ws1))for w in lst])
tab(POST/'03_直接系数.csv',['基因','直接','直接去COEUR'],zip(dev['nm'][M],beta0,beta1))
out={};maxdiff=0.
for cohort in ('s92','r29'):
    x=e[cohort][:,M].astype(float)
    i,j=np.triu_indices(len(x),1);d=np.sign(x[i]-x[j])
    b=np.stack([beta0,beta1]);v=d@b.T
    assert np.allclose((-d)@b.T,-v,rtol=0,atol=1e-14)
    for n,(l,r)in enumerate(zip(i,j)):
        for z in range(2):
            val=math.fsum(q*(int(a>c)-int(a<c))for a,c,q in zip(x[l],x[r],b[z]))
            maxdiff=max(maxdiff,abs(val-v[n,z]))
            assert abs(v[n,z])>1e-12 and (val>0)==(v[n,z]>0)
    out[cohort+'i']=i;out[cohort+'j']=j;out[cohort+'pred']=vote(v)
assert maxdiff<1e-12
arrays(POST/'04_事后对照方向.npz',**out)
savej(POST/'05_训练检查.json',{'开发单独记录人数':72,'贡献者':sum(w[1]+w[2] for w in ws),'训练对':sum(w[3]for w in ws),'来源数':len(ws),'去COEUR人数':sum(w[1]+w[2] for w in ws1),'去COEUR对':sum(w[3]for w in ws1),'系数与增广重建最大差值':max(err),'矩阵与逐对最大差值':maxdiff})
seal(POST/'06_事后训练记录.json',[plan,Path(__file__).resolve(),*sorted(POST.glob('0[1-5]_*'))],'V6 追加，已知原结果。只训练单独两组。含去 COEUR 固定敏感性，未动原规则。')
print(rows,ws,js(POST/'05_训练检查.json'))
