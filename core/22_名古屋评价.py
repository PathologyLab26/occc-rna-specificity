import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from vision6 import *
print('预测锁定',check(PRED/'01_外测图像预测封存.json'))
check(TRA/'04_图像模型封存.json');check(ST/'03_计数指纹.json')
tab1=[];plots=[]
for c in JP:
    p=load(PRED/(c+'.npz'));tab1.append(scores(p,c))
    for kind,key in [('full','F'),('tri','T')]:
        b=block(c,kind);s=bm(b)[:,0]
        for j,u in enumerate(b['coord']):
            plots.append([c,kind,*u,b['spots'][j],s[j],*p[key][:,j],*([p['L'][1,j],p['R'][1,j]]if kind=='tri'else['',''])])
a,ok=aggregate(tab1,'预定8例');b,extra=aggregate([r for r in tab1 if r[1]!='图像质量受限'],'另排除QC03和06')
print('外测',a[0],'主条件',ok,'敏感性',b[0],extra)
files=[]
files.append(tab(CHK/'01_名古屋逐例.csv',HROW,tab1))
files.append(tab(CHK/'02_名古屋逐块.csv',['标本','范围','行','列','点数','实测Z','基础','增强','左移增强','右移增强'],plots))
files.append(tab(CHK/'03_外测与删例.csv',HSUM,a+b))
files.append(savej(CHK/'04_门槛.json',{'通过':ok,'另排除两份图像质量受限':extra,'纳入':JP,'排除后核查':[k for k in JP if qcm[k]!='图像质量受限'],'门槛':'同批可比>=6，增强相关、增强减基础、三窗原位减错位三者中位数均正，且逐人删除后仍均正。主判断用预定8例。','OCCC解释':('可做逐例技术示范'if ok else'到此停止图像解释，仅保留独立实测空间分析。')}))
seal(CHK/'05_外测锁定.json',files+[PRED/'01_外测图像预测封存.json',J/'22_名古屋评价.py'],'名古屋技术检验完成，按预定条件判断下一步。')
