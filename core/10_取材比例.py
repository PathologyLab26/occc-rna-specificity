"""V6 R12、R13。记录相同者不计对错，每轮抽人再筛选。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from eval6 import *
q,b=inputs();P0,_=preds();v=P0[0];g=q['g'];p=q['pur'];d=q['dep']
w=boot0(b);n=len(g);loss=1.-np.eye(n);tag=lambda i:'S%03d'%(i+1)
depth=np.maximum.outer(d,d)<=1.25*np.minimum.outer(d,d)
rows=[];loo0=[];reuse=[];summary=[];raw={}
for tit,tol,lim,count in [('any',1e-8,False,936),('gap10',10,False,805),('gap20',20,False,530),('gap30',30,False,352),('gap20_depth',20,True,162)]:
    for t,key in enumerate('AP'):
        score=[];low=[];tot=0;num=0
        for grp in GRP:
            ids=np.where(g==grp)[0];xx=np.ix_(ids,ids)
            high=((p[:,None]-p[None,:])>=tol)[xx]
            if lim:high&=depth[xx]
            assert not np.any(high&high.T)
            cm=v[t][xx][high]
            ct=len(cm);tot+=ct
            wins,ties,loses=[int(sum(cm==a))for a in [1,0,-1]]
            u=high.sum(0)+high.sum(1);m=np.count_nonzero(u);num+=m
            for k,f in enumerate(ids):reuse.append([tit,key,'g'+grp,tag(f),int(np.isfinite(p[f])),u[k],high[k].sum(),high[:,k].sum()])
            def rate(ww):
                mu=ww[:,ids]
                return div(((mu@(high*((v[t][xx]+1.)/2)))*mu).sum(1),((mu@high)*mu).sum(1))
            r=rate(w);z=rate(loss);score.append(r);low.append(z)
            assert np.isclose(r[0],(wins+ties/2)/ct)
            rows.append([tit,key,'g'+grp,m,ct,wins,ties,loses,*ci(r),np.nanmin(z),np.nanmax(z)])
        assert tot==count
        r=np.mean(score,axis=0);zl=np.mean(low,axis=0)
        rows.append([tit,key,'四组等权',num,tot,None,None,None,*ci(r),np.nanmin(zl),np.nanmax(zl)])
        raw[tit+key]=r
        if tit.startswith('gap20'):
            print(tit,key,num,'四组',np.array(score)[:,0].round(3),'平均/区间',np.round(ci(r)[:3],3))
            for z in range(n):
                loo0.append([tit,key,tag(z),'g'+g[z],int(np.isfinite(p[z])),*[v0[z]for v0 in low],zl[z]])
    if tit=='gap20_depth':assert num==80
tab(MT/'01_同组偏向.csv',['条件','规则','同组','有可比对人数','对数','选较高','平','选较低','较高方得分','95%下限','95%上限','有效重抽','删一人最小','删一人最大'],rows)
tab(MT/'02_同组每例复用.csv',['条件','规则','组','代号','比例已知','复用','作高端','作低端'],reuse)
tab(MT/'03_同组删一人.csv',['条件','规则','删除','组','比例已知','均无','仅A','仅P','均有','四组等权'],loo0)
arrays(MT/'04_同组重抽.npz',**raw)
def anchor(grp,dx,dp,drop=-1):
    own=np.where((g==grp)&np.isfinite(p)&(np.arange(n)!=drop))[0]
    other=np.where((g==('01'if grp=='10' else '10'))&np.isfinite(p)&(np.arange(n)!=drop))[0]
    out=[];ok=[]
    for i in own:
        ix=other[depth[i,other]]if dp else other
        lo=ix[p[ix]<=p[i]-dx];hi=ix[p[ix]>=p[i]+dx]
        ok.append([tag(i),len(lo),len(hi),int(bool(len(lo)and len(hi)))])
        if not len(lo)or not len(hi):continue
        a=((v[:,i,lo]+1.)/2).mean(1);b=((v[:,i,hi]+1.)/2).mean(1)
        out.append([i,len(lo),len(hi),*a,*b,*(a-b)])
    return out,ok
detail=[];feas=[];lout=[];avg=[]
for j,gr in enumerate(['10','01']):
    drop=np.where(np.isin(g,['10','01'])&np.isfinite(p))[0];assert len(drop)==32
    for tit,dx,dp,tar in [('gap10',10,False,[14,9]),('gap10_depth',10,True,[9,6]),('gap20可行性',20,False,[5,2])]:
        z,ok=anchor(gr,dx,dp)
        assert len(z)==tar[j];feas.extend([[tit,'g'+gr,*a]for a in ok])
        if dx==20:continue
        detail.extend([[tit,'g'+gr,tag(row[0]),*row[1:]]for row in z])
        sets0={r[0]:np.asarray(r[7:])for r in z}
        vals=np.mean(np.array(z)[:,3:],axis=0);ranges=[]
        for i in drop:
            w0,_=anchor(gr,dx,dp,i)
            same=[r[0]for r in w0];assert set(same)<=set(sets0)
            # 换掉对侧标本后，可能既有可比对象变化也有原固定者失去资格。
            base=np.mean([sets0[x]for x in same],0)if same else np.full(2,np.nan)
            cur=np.mean(np.array(w0)[:,7:],0)if same else np.full(2,np.nan)
            change1=base-vals[4:];change2=cur-base
            lout.append([tit,'g'+gr,tag(i),'固定组'if g[i]==gr else '对照组',len(same),*cur,*change1,*change2]);ranges.append([len(same),*cur])
        z0=np.asarray(ranges)
        if tit=='gap10':assert z0[:,0].min()==[12,5][j]
        for t,k in enumerate('AP'):
            avg.append([tit,'g'+gr,k,len(z),vals[t],vals[2+t],vals[4+t],int(z0[:,0].min()),int(z0[:,0].max()),np.nanmin(z0[:,1+t]),np.nanmax(z0[:,1+t])])
        print(tit,gr,len(z),'选择差 A/P',vals[4:].round(3))
tab(MT/'05_固定标本资格.csv',['条件','固定组','代号','低侧人数','高侧人数','合格'],feas)
tab(MT/'06_两侧逐人差.csv',['条件','固定组','代号','低侧人数','高侧人数','低侧A','低侧P','高侧A','高侧P','差A','差P'],detail)
tab(MT/'07_两侧删例分解.csv',['条件','固定组','移除','角色','还合格','A新差','P新差','A固定者更换影响','P固定者更换影响','A对方更换影响','P对方更换影响'],lout)
tab(MT/'08_两侧固定标本汇总.csv',['条件','固定组','规则','合格数','面对低比例','面对高比例','选择差','删后最少','删后最多','删后最小差','删后最大差'],avg)
