import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from vision6 import *
check(IMG/'00_开发和外测特征.json');check(ST/'02_几何指纹.json')
xx={};yy={}
for c in AU:
    cd,x=features(c)
    b=block(c,'full')
    assert np.array_equal(cd,b['coord'])
    xx[c]=x;yy[c]=bm(b)[:,0]
assert len(xx)==8 and not set(AU)&set(JP+MO)
obs=[];logs=[];saved=[]
for c in AU+['final']:
    cohort=[a for a in AU if a!=c]
    mod=[fit_images(cohort,xx,yy,flag)for flag in (False,True)]
    for h,k in enumerate(mod):
        assert c not in set(k['train'])
        logs.append([c,h,len(k['train']),sum(len(yy[u])for u in cohort),sum(k['ids']<11),sum(k['ids']>=11),k['intercept'],np.linalg.norm(k['coef'])])
        saved.append(arrays(TRA/(c+'_'+str(h)+'.npz'),**k))
    if c!='final':
        pred=make_predictions(c,mod);obs.append(scores(pred,c))
        saved.append(arrays(TRA/(c+'_holdout.npz'),**pred))
saved.append(tab(TRA/'01_澳大利亚留一人.csv',HROW,obs))
saved.append(tab(TRA/'02_折内缩放与人数.csv',['留出','增强','训练人数','训练块','基础列','图像列','截距','系数范数'],logs))
su,_=aggregate(obs,'澳大利亚')
saved.append(tab(TRA/'03_开发留出汇总.csv',HSUM,su))
seal(TRA/'04_图像模型封存.json',saved+[J/'20_图像开发.py',J/'vision6.py',J/'21_图像仅预测.py',J/'22_名古屋评价.py',IMG/'00_开发和外测特征.json',ST/'02_几何指纹.json'],'澳大利亚8人，基线和增强系数及后续预测和评估程序。外测没有参与拟合。')
print('AU',su[0],now())
