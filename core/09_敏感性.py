import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
q,b=inputs();pred,names=preds();g=q['g'];p=q['pur'];dep=q['dep'];b=boot0(b)
restrict={'noPtext':(~q['ptype'],None),'noTP53':(~q['tp'],None),'complete':(np.isfinite(p),None),'gap10':(None,abs(p[:,None]-p[None,:])<=10),'gap5':(None,abs(p[:,None]-p[None,:])<=5),'depth125':(None,np.maximum.outer(dep,dep)<=1.25*np.minimum.outer(dep,dep))}
r0={};rows=[];deltas=[];num=[];cat=[];ch=[];rs=[];dist=[]
for t,a in enumerate('AP'):
    for name in names[:12]+list(restrict):
        k,m=restrict.get(name,(None,None));v=pred[names.index(name)] if name in names else pred[0]
        out,parts=run(v,g,t,b,k,m,False);r0[t,name]=out
        for z in parts:num.append([name,a,*z])
        if name=='gap10':assert [z[3]for z in parts]==[[195,165,305,100],[149,217,305,100]][t]
        if name=='complete':assert [z[3]for z in parts]==[[504,406,812,252],[392,522,812,252]][t]
        for h,x in out.items():
            rows.append([name,a,h,*ci(x,.025 if name=='main'and h in ('S','D')else .05)])
            bases=['main']if name!='main'else[]
            if name in ('gap10','gap5'):bases+=['complete']
            if name=='fixed':bases+=['five']
            for old in bases:
                d=x-r0[t,old][h]
                deltas.append([name,old,a,h,*ci(d),int((x[0]-.5)*(r0[t,old][h][0]-.5)<0)if h not in ['S-D','T-D']else int(x[0]*r0[t,old][h][0]<0)])
    for src,dst in [('self','main'),('main','139'),('139','141'),('main','141'),('self','141'),('five','fixed')]:
        st0=pred[names.index(src),t];st1=pred[names.index(dst),t]
        temp=[]
        for h,(i,j)in sets(g,t).items():
            f=st0[np.ix_(i,j)];r=st1[np.ix_(i,j)]
            N=f.size
            counts=np.array([int(np.sum((f==x)&(r==y)))for x,y in [(-1,1),(1,-1),(-1,0),(0,1),(1,0),(0,-1),(-1,-1),(0,0),(1,1)]])
            assert counts.sum()==N
            change=(counts[0]-counts[1]+.5*(sum(counts[2:4])-sum(counts[4:6])))/N
            est=ci(r0[t,dst][h]-r0[t,src][h])
            assert abs(est[0]-change)<1e-12
            ch.append([src,dst,a,h,N,*counts,*est,100*change])
            temp.append((N,counts))
        for h,pick in [('T',temp),('S',temp[:2])]:
            N=sum(n for n,c in pick);cnt=sum(c for n,c in pick)
            est=ci(r0[t,dst][h]-r0[t,src][h])
            ch.append([src,dst,a,h,N,*cnt,*est,100*est[0]])
    def simple(w):
        r={k:.5+.5*w[np.ix_(i,j)].mean()for k,(i,j)in sets(g,t).items()}
        r['S']=.5*(r['C0']+r['C1']);return r
    for j in range(12,len(names)):
        o=simple(pred[j,t])
        for h in ['C0','C1','S','D','B']:
            rs.append([names[j],a,h,o[h],o[h]-r0[t,'five'][h][0]])
    for h in ['C0','C1','S','D','B']:
        d=r0[t,'fixed'][h][0]-r0[t,'five'][h][0]
        ar=np.array([x[-1]for x in rs if x[1:3]==[a,h]])
        assert len(ar)==200
        dist.append([a,h,d,*np.quantile(ar,[0,.025,.5,.975,1]),int(np.sum(ar>=d-1e-14)),len(ar)])
tab(EV/'18_敏感性分层人数.csv',['方案','目标','层','目标人数','对照人数','对数','胜','平','负','一致率','目标最大复用','对照最大复用','最大占比'],num)
tab(EV/'19_敏感性及区间.csv',['方案','目标','指标','估计','下限','上限','有效重复'],rows)
tab(EV/'20_同轮差值.csv',['新方案','参照','目标','指标','新减旧','下限','上限','有效重复','点估计反向'],deltas)
tab(EV/'21_同对纠错.csv',['原','新','方向','层','对数','错到对','对到错','错到平','平到对','对到平','平到错','维持错','维持平','维持对','一致率差','下限','上限','有效重复','每百对净变化_S按背景等权'],ch)
tab(EV/'22_随机分组200轮.csv',['轮次','目标','比较','一致率','相对普通差'],rs)
tab(EV/'23_固定背景训练与随机对照.csv',['目标','比较','固定减普通','随机最小','随机P2.5','随机中位','随机P97.5','随机最大','随机不低于固定次数','总轮次'],dist)
for a in 'AP':
    for h in ['S','D']:print(a,h,' '.join(x[0]+' %.3f'%x[3]for x in rows if x[1:3]==[a,h]))
print('固定训练比较',[(a,h,round(d,3),s)for a,h,d,*u,s,n in dist if h in ('S','D')])
