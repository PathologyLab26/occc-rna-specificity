"""严格限于图像在外测达到预设门槛后的技术示范。临床判别分析不回填。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from vision6 import *
from region6 import *
check(CHK/'05_外测锁定.json');assert js(CHK/'04_门槛.json')['通过']
check(PRED/'02_OCCC图像预测封存.json');check(ST/'03_计数指纹.json')
t=[];raw=[];matches=[];group={}
for c in OC:
    p=load(PRED/(c+'.npz'));t.append(scores(p,c));b=block(c,'full')
    y=bm(b)[:,0];x=p['F'][1]
    for j,u in enumerate(b['coord']):raw.append([c,*u,b['spots'][j],y[j],p['F'][0,j],x[j]])
    print(c,'块数、基准、增强、增量、错位差',t[-1][2],*np.round([t[-1][k]for k in (4,5,6,12)],4))
    if c not in MO:continue
    a=block(c,'mol')
    for k in ('coord','spots','x','tot','res'):assert np.array_equal(a[k],b[k]),(k,c)
    g=splits(b,x);h=splits(b,y);assert np.array_equal(g[0],h[0])
    for k,z in [(1,'低'),(2,'高')]:
        matches.append([c,z,len(g[k]),len(h[k]),len(set(g[k])&set(h[k])),len(set(g[k])&set(h[3-k]))])
    group[c]=b,x
files=[]
files.append(tab(CHK/'06_OCCC示范.csv',HROW,t))
files.append(tab(CHK/'07_OCCC逐块.csv',['切片','行','列','点数','实测Z','基础','增强'],raw))
files.append(tab(CHK/'08_取区重合.csv',['切片','组','图像','实测','同组交集','相反组交集'],matches))
dest=ST/'08_图像取区'
zone_outputs('图像排序',group,dest)
files+=list(dest.glob('*.*'))
seal(CHK/'09_三片示范锁定.json',files+[J/'25_OCCC图像示范.py',PRED/'02_OCCC图像预测封存.json',CHK/'05_外测锁定.json'],'仅定位，原位读出与图像排序分开。未通过保留标记的切片不进入图像划区替换。')
