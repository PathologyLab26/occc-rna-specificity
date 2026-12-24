import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from ridge6 import *
check(IN/'08_开发输入指纹.json')
D=load(IN/'06_仅开发.npz');n,p=D['x'].shape
src=D['s'];nm=D['nm'];y=D['y'];assert (n,p)==(197,141)
mask=np.ones(n,bool)
main=np.array([r['主规则118']=='1' for r in ft()]);assert sum(main)==118
base=[k for k in sorted(set(src))if len(set(y[src==k,0]+2*y[src==k,1]))==4]
full=np.isin(src,base);assert sum(full)==173
us=D['un']==1;nd=us&(D['nod']==1);rn=np.random.default_rng(RAND)
names=[];details=[];wrows=[];weights=[]
def mk(name,sub=mask,feat='main',lam=1.,eq=False,how='normal'):
    co=[]
    for t in range(2):
        col={'main':main,'self':nm==TARGET[t],'139':~np.isin(nm,TARGET),'141':np.ones(p,bool)}[feat]
        b=blocks(D,sub,col)if how!='random'else bc
        w,log=fit(b,t,how,rn,lam,eq)
        a=np.zeros(p);a[col]=w;co.append(a)
        assert len(w)=={'self':1,'main':118,'139':139,'141':141}[feat]
        pairs=sum(r[3]for r in log)
        if name=='main':assert pairs==[3006,2931][t]
        if how!='normal':assert pairs==[1369,1302][t]
        if name=='five':assert pairs==[2919,2852][t]
        details.append([name,'AP'[t],sum(sub),len(w),lam,how,'等权' if eq else 'mn/(m+n)',len(log),pairs,float(np.linalg.norm(w))])
        if how!='random':
            for st in b:
                q=[r for r in log if r[0]==st]
                if not q:
                    g=b[st][1][:,t];q=[(st,sum(g),len(g)-sum(g),0,0.)]
                wrows.append([name,'AP'[t],*q[0]])
    weights.append(np.array(co));names.append(name)
bc=blocks(D,full,main)
bl=blocks(D,mask,main)
hs=['C0','C1','B','D','T','S'];cv=[];cvcoef={};metrics={}
for title,sub,how in [('main',bl,'normal'),('five',bc,'normal'),('fixed',bc,'fixed')]:
    c,z,co=calc(sub,how)
    for t,a in enumerate('AP'):
        for k,st in enumerate(sub):
            yy=sub[st][1];gx=yy[:,0]+2*yy[:,1]
            for j,h in enumerate(hs):
                line=list(c[t,k,j,:4].astype(int)) if j<5 else [None]*4
                cv.append([title,st,a,h,len(yy),*np.bincount(gx,minlength=4),*line,z[t,k,j],''if np.isfinite(z[t,k,j])else '缺比较组'])
    cvcoef[title]=co;metrics[title]=z
    print(title,'S,D,T 来源等权',mean_s(z)[:,[5,3,4]].round(4))
    if title=='main':
        assert list(c[:,:,3,0].sum(1))==[367,367]
        assert np.all(np.isfinite(z[:,:,3]).sum(1)==6)and np.all(np.isfinite(z[:,:,5]).sum(1)==5)
        assert np.all(c[:,list(sub).index('COEUR'),3,0]==322)
mk('main')
for feat in ['self','139','141']:mk(feat,feat=feat)
mk('noCOEUR',src!='COEUR');mk('equal',eq=True);mk('pre190',us);mk('noDist171',nd)
mk('lambda0.1',lam=.1);mk('lambda10',lam=10.)
mk('five',full);mk('fixed',full,how='fixed')
assert np.max(abs(weights[names.index('noCOEUR')][:,main]-cvcoef['main'][:,list(bl).index('COEUR')]))<1e-11
for i in range(200):mk('rand%03d'%(i+1),full,how='random')
assert len(names)==len(set(names))==212
W=np.array(weights)
assert np.all(W[0,:,~main]==0)
tab(DEV/'01_开发来源留出.csv',['训练','留出来源','目标','层','例数','均无','仅A','仅P','均有','对数','对','平','错','一致率','缺失原因'],cv)
tab(DEV/'02_开发规则.csv',['版本','方向','训练范围人数','特征','lambda','组对','来源权重','可用来源数','组对数','系数范数'],details)
tab(DEV/'03_训练来源权重.csv',['版本','方向','来源','有记录','未记录','组对数','权重'],wrows)
tab(DEV/'04_系数.csv',['输入']+[a+'_'+s for s in names[:12] for a in 'AP'],[[g,*W[:12,:,i].ravel()]for i,g in enumerate(nm)])
arrays(DEV/'05_开发规则.npz',w=W,nm=nm,main=main,names=names)
arrays(DEV/'06_来源留出系数.npz',source=list(bl),five_src=base,nm=nm[main],**cvcoef)
savej(DEV/'07_计算环境.json',dict(Python=sys.version,系统=platform.platform(),numpy=np.__version__,openpyxl=openpyxl.__version__,R=js(IN/'07_开发稽核.json')['R'],PCG64=[RAND,PERM,BOOT],平局=TOL))
files=[J/q for q in ['02_开发封存.py','ridge6.py','core6.py','03_联合置换.py']]+[IN/'08_开发输入指纹.json',PRO]+list(DEV.glob('0[1-7]_*'))
seal(DEV/'08_模型封存.json',files,'197人主开发，含全部固定敏感性及200轮假分组，RNA单独预测前封存。')
print('已封存',W.shape,now())
