import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from core6 import *
check(EV/'05_计分输入封存.json');check(BL/'00_两队列预测封存.json')
f=[r for r in ft()if r['染色体']not in ['1','3']]
s=''.join(r['原文符号']+'\t'+r['GENCODE版本号']+'\n'for r in f)
b,log=rscript(J/'08_R_rebuild.R',[E],s.encode('ascii'));print(log[:450])
z={k.split()[0]:np.array(k.split()[1:],float) for k in b.decode().splitlines()}
model=load(DEV/'05_开发规则.npz');pred=load(BL/'s92_all.npz');g=load(EV/'01_外部参照.npz')['g']
err=abs(z['co']-model['w'][0][:,model['main']].ravel()).max()
err2=abs(z['margins']-pred['margin'][0].T.ravel()).max()
mismatch=int(np.sum(z['votes']!=pred['v'][0].T.ravel()))
assert (z['labels']==np.array([GRP.index(q)for q in g])).all()
assert err<1e-11 and err2<1e-10 and mismatch==0
c=read(EV/'11_同对九格.csv')[:9];n=[int(x['对数'])for x in c]
assert np.array_equal(z['counts'],[sum(n[:3]),sum(n[::3]),n[0],n[8]])
# 另用实际重抽子样本逐例还原，核对权重式。
B=load(EV/'03_10000轮整例次数.npz')['b']
sco=load(EV/'10_主外部重抽.npz')
V=np.zeros((2,len(g),len(g)),int)
V[:,pred['i'],pred['j']]=z['votes'].reshape(-1,2).T
V=V-V.transpose(0,2,1)
for k in range(0,10000,47):
    ix=[np.repeat(np.where(g==q)[0],B[k,g==q])for q in GRP]
    for t,q in enumerate('AP'):
        a,n=(ix[1],ix[2]) if t==0 else (ix[2],ix[1])
        C=lambda i,j:((1.+V[t][np.ix_(i,j)])/2).mean()
        for key,val in [('D',C(a,n)),('S',(C(a,ix[0])+C(ix[3],n))/2),('T',C(np.r_[a,ix[3]],np.r_[n,ix[0]]))]:
            assert abs(val-sco[q+key][k+1])<1e-13
m=dict(方法='R 4.5.0 从原始公开表和RDS独立重算。118项按染色体重选，增广最小二乘QR求解，openxlsx重读两份外部工作簿，组合正反两方向独立计分',标签不符=0,系数最大绝对差=err,内积最大绝对差=err2,逐向判断比较=8372,方向不符=mismatch,直接比较A对P对双对双错=z['counts'].astype(int),显式恢复抽样逐次重算轮数=len(range(0,10000,47)))
savej(QA/'01_独立重建主分析.json',m)
print(m)
