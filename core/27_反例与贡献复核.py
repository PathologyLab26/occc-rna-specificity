"""假设范围、反例与依赖配对的分解区间。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
q,b=inputs();g=q['g'];u=preds()[0][0];B=boot0(b);f=read(EV/'02_外部流向.csv')
n0=int(f[2]['仅A'])*int(f[2]['仅P']);n1=int(f[0]['仅A'])*int(f[0]['仅P'])
assert n0==266 and n1==300
f1=[];f2=[];f3=[]
for t,k in enumerate('AP'):
    scores,l=run(u,g,t,B);v=scores['D'][0]*n0
    f1.append([k,n0,v,n1-n0,n1,v/n1,(v+n1-n0)/n1])
    a=np.zeros(len(B))
    for h,_,_,n,*_ in l:
        w=n/sum(s[3]for s in l)
        gap=w*(scores[h]-scores['D'])
        a+=gap
        f2.append([k,h,w,*ci(gap)])
    assert np.max(np.abs(a-scores['T-D']))<1e-13
    f2.append([k,'T-D',1.,*ci(a)])
    assert np.max(np.abs(a-load(EV/'10_主外部重抽.npz')[k+'T-D']))<1e-13
A,P1=[np.asarray([int(v[i]) for v in GRP])for i in [0,1]]
for lab,v in [('count',[A+P1,A+P1]),('P only',[P1,P1]),('A and -A',[A,-A]),('own only',[A,P1]),('2A+P and A+2P',[2*A+P1,A+2*P1])]:
    s=np.stack([np.asarray([x[GRP.index(h)]for h in g])for x in v])
    val=np.sign(s[:,:,None]-s[:,None,:])
    for t,k in enumerate('AP'):
        o,_=run(val,g,t,B[:1])
        f3.append([lab,k,*v[t],*[o[y][0]for y in ['T','S','D','X']]])
        if lab=='count':assert o['D']==.5 and o['S']==1
        if lab=='2A+P and A+2P':assert o['D']==1 and o['S']==1 and o['X']==1
print('未观察的34对',f1)
print('贡献',[(r[0],r[1],*[round(x*100,2)for x in r[3:6]])for r in f2])
tab(QA/'05_缺测假设.csv',['规则','实测对','得分','缺测对','假设对数','全错假设','全对假设'],f1)
tab(QA/'06_构成配对分解.csv',['规则','层','权重','对总差贡献','描述性95%下限','描述性95%上限','有效抽样'],f2)
tab(QA/'07_数学反例非实测.csv',['人为赋分','规则','均无','仅A','仅P','均有','总体','固定背景','两单独组','改用另一规则'],f3)
