import sys,bisect
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
def ways(b,k):
    res=[Counter()for i in range(k+1)];res[0][0]=1
    for a,v in enumerate(b):
        for j in reversed(range(1,min(a+1,k)+1)):
            for z,n in res[j-1].items():res[j][z+int(v)]+=n
    assert sum(res[k].values())==math.comb(len(b),k)
    return res[k]
def exact(u,G):
    parts=[];base=[];obs=[];tot=1
    for i,j in G:
        l=np.r_[i,j];z=u[np.ix_(l,l)];scores=z.sum(1)
        N=int(scores[:len(i)].sum());assert N==int(u[np.ix_(i,j)].sum())
        f=ways(scores,len(i));parts.append(f);tot*=sum(f.values())
        base.append(len(i)*len(j));obs.append(N)
    if len(parts)==1:
        win=sum(v for k,v in parts[0].items()if k>=obs[0])
    else:
        s,t=base;c,e=obs;v=sorted(parts[1])
        acc=[0]*(len(v)+1)
        for i in reversed(range(len(v))):acc[i]=acc[i+1]+parts[1][v[i]]
        win=sum(n*acc[bisect.bisect_left(v,e-((k-c)*t//s))]for k,n in parts[0].items())
    return (1+np.mean(np.array(obs)/base))/2,win,tot,win/tot
q,b=inputs();v,names=preds();u=v[0];g=q['g'];b=boot0(b)
sumtab=[];parts=[];diag=[];perm=[];safeint=[];reps={};res={}
for t,a in enumerate('AP'):
    o,pars=run(u,g,t,b);res[a]=o;N=sum(r[3]for r in pars)
    assert N==[2107,2112][t]and [r[3]for r in pars]==[[551,420,870,266],[406,570,870,266]][t]
    for k,x in o.items():
        lev=.025 if k in ('S','D')else .05
        sumtab.append([a,k,1-lev,*ci(x,lev)]);reps[a+k]=x
    for row in pars:
        h=row[0];w=row[3]/N
        parts.append([a,*row,w,w*(o[h][0]-o['D'][0])])
    assert abs(sum(s[-1]for s in parts if s[0]==a)-o['T-D'][0])<1e-12
    m=sets(g,t)
    for k in ['S','D']:
        blocks=[m['C0'],m['C1']]if k=='S'else[m['D']]
        est,count,total,p=exact(u[t],blocks)
        assert abs(est-o[k][0])<1e-12
        perm.append([a,k,est,str(count)+' / '+str(total),p])
        V=sum(1/min(len(i),len(j))for i,j in blocks)/len(blocks)**2
        for z in (2,4):
            w=math.sqrt(V*math.log(2*z/.05)/2)
            safeint.append([a,k,z,est,w,max(0,est-w),min(1,est+w)])
for m in ['S','D']:
    a,p=[ci(res[t][m],.025)for t in 'AP']
    demo=all(r[2]>r[1]>.5 for r in (a,p))
    sumtab.append(['min',m,.95,*[min(r,s) for r,s in zip(a,p)]])
    print(m,'两方向下限均超过0.5且未退化',demo)
tab(EV/'06_主外部两问.csv',['规则','指标','区间水平','估计','下限','上限','有效重抽次数'],sumtab)
tab(EV/'07_四层计数与分解.csv',['规则','层','目标组人数','比较组人数','对数','胜','平','负','一致率','目标最大复用','比较最大复用','最大占比','总体权重','对T减D贡献'],parts)
tab(EV/'08_条件精确重排.csv',['规则','指标','一致率','不低于观察的分配数与全部分配数','单侧尾概率'],perm)
tab(EV/'09_整例有限样本保守界.csv',['规则','指标','同时覆盖指标数','估计','半宽','下限','上限'],safeint)
arrays(EV/'10_主外部重抽.npz',**reps)
dc,nr=preds('r29');assert nr==names
data=[('主外部92',u,g,'S'),('Dai27',dc[0][:,q['rec']][:,:,q['rec']],q['gre'][q['rec']],'R'),('Dai29含NA',dc[0],q['gre'],'R')]
L=[];ninecnt=[];cats=[];orient=[];sing=[];walk=[];ext=[]
for title,dec,grp,pre in data:
    bt=b if title=='主外部92'else np.ones((1,len(grp)))
    ix,jx,am,pm=direct(dec,grp)
    i,j=pairidx(len(grp));s=dec[0,i,j]*dec[1,i,j]
    ori=[len(i),np.sum(s>0),np.sum(s<0),np.sum(s==0)]
    orient.append([title,*ori,*[x/len(i)for x in ori[1:]]])
    for t,a in enumerate('AP'):
        o,pr=run(dec,grp,t,bt)
        assert abs(o['D'][0]-(am if t==0 else pm).mean()*.5-.5)<1e-10
        for h,est in o.items():
            if h in ['C0','C1','B','D']:
                line=next(x for x in pr if x[0]==h)
                row=line[1:7]
            else:row=['']*6
            ext.append([title,a,h,*row,est[0]])
    cnt,cat=nine(dec,grp,bt)
    for k,c in enumerate(cnt):ninecnt.append([title,['对','平','错'][k//3],['对','平','错'][k%3],c,sum(cnt),c/sum(cnt)])
    for h,cc in zip(['同时正确','同时错误','仅一条正确且无平局','至少一个平局'],cat):cats.append([title,h,*ci(cc)])
    rows=loo(dec,grp,pre)
    if title=='Dai27':
        # 27人口径沿用29人按原Pre号排序的代号
        for r in rows:r[0]='R'+str(np.flatnonzero(q['rec'])[int(r[0][1:])-1]+1).zfill(3)
    L.extend([[title,*r]for r in rows])
    for h,k in [('DA',3),('DP',4),('Q',5),('同时正确',6)]:
        vals=np.array([r[k]for r in rows])
        sing.append([title,h,len(vals),min(vals),max(vals),sum(vals<.5),sum(vals==.5),sum(vals>.5)])
    print(title,cnt,'删例区间',[(s[1],round(s[3],3),round(s[4],3))for s in sing[-4:]])
    for m,f in enumerate(ix):
        for n,h in enumerate(jx):
            def reindex(z):return int(np.flatnonzero(q['rec'])[z])if title=='Dai27'else z
            walk.append([title,pre+str(reindex(f)+1).zfill(3),pre+str(reindex(h)+1).zfill(3),am[m,n],pm[m,n]])
tab(EV/'11_同对九格.csv',['范围','A判断','P判断','对数','合计','比例'],ninecnt)
tab(EV/'12_同对四类.csv',['范围','类别','比例','95%下限','95%上限','有效重抽次数'],cats)
tab(EV/'13_全部无序对方向.csv',['范围','对数','同向','反向','含平','同向比','反向比','含平比'],orient)
tab(EV/'14_直接比较删一人.csv',['范围','移除代号','组','剩余对数','DA','DP','Q','同时正确'],L)
tab(EV/'15_删一例范围.csv',['范围','指标','轮数','最小','最大','低于一半','恰好一半','高于一半'],sing)
tab(EV/'16_分场景指标.csv',['范围','规则','指标','目标人数','比较人数','对数','胜','平','负','估计'],ext)
tab(EV/'17_直接比较双向逐格.csv',['范围','仅A代号','仅P代号','A对1错-1平0','P对1错-1平0'],walk)
print('精确重排',[(i[0],i[1],i[-1])for i in perm])
