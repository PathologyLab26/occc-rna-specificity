from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
globals().update({k:v for k,v in runpy.run_path(str(here/'01_alignment.py')).items()if not k.startswith('__')and k!='main'})

from collections import Counter
import time
tic=time.perf_counter()
def summarize_two():
    rows=[];rand=[];raw=[]
    assert all(n=='rand%03d'%(k+1)for k,n in enumerate(names[12:]))
    for j,(tag,groups,T,B) in enumerate(cases):
        if B is None:B=boot(groups,2026122310+j)
        pred=s if tag=='primary'else r[:,:,ii][:,:,:,ii] if tag=='rec27'else r
        assert np.array_equal(pred[0],T)
        for contrast in ['W','D',*GRP]:
            i,l=pairs(groups,contrast)
            v0=vals(pred[names.index('five')],groups,contrast,B)[1]
            v1=vals(pred[names.index('fixed')],groups,contrast,B)[1]
            for k,measure in [(0,'same'),(2,'excess')]:
                diff=v1[:,k]-v0[:,k]
                rows.append([tag,contrast,measure,index(groups,i,l),len(i),v0[0,k],v1[0,k],*ci(diff)])
                scores=stats(pred[12:,0][:,i,l],pred[12:,1][:,i,l],np.ones(len(i)),contrast=='D')[:,k]
                raw.extend([[tag,contrast,measure,t+1,d]for t,d in enumerate(scores-v0[0,k])])
                rand.append([tag,contrast,measure,diff[0],*np.quantile(scores-v0[0,k],[.025,.5,.975]),(scores<=v1[0,k]+1e-14).sum(),len(scores)])
    tab(Q/'14_pair_training.csv',['series','contrast','measure','n','pairs','five','matched','difference','q025','q975','usable'],rows)
    tab(Q/'15_random_training.csv',['series','contrast','measure','difference','q025','median','q975','no_greater','total'],rand)
    tab(Q/'16_random_training_draws.csv',['series','contrast','measure','round','difference'],raw)
    for rr0,cc in zip(rows,rand):
        if rr0[1]in('D','W')and rr0[2]=='same':print(rr0[0:3],np.round(rr0[5:10],3),np.round(cc[4:],4))
def reweight():
    five=load(DEV/'06_来源留出系数.npz')['five_src']
    ok=np.isin(st,five);assert ok.sum()==173 and len(five)==5
    rng=np.random.default_rng(2026122315);N=10001
    row=np.zeros((N,len(x)),dtype=np.int16)
    groups=np.array(['%d%d'%tuple(ab)for ab in y])
    for k in sorted(five):
        for gr in sorted(GRP):
            i=np.flatnonzero((st==k)&(groups==gr));n=len(i)
            assert n>0
            row[0,i]=1;row[1:,i]=rng.multinomial(n,np.ones(n)/n,N-1)
    assert (row.sum(axis=1)==173).all()
    inps=[]
    for t in [0,1]:
        i,j=np.where((st[:,None]==st[None,:])&ok[:,None]&(y[:,t,None]==1)&(y[None,:,t]==0))
        allwt=np.zeros(len(i));mtwt=np.zeros(len(i));h=y[:,1-t]
        for name in sorted(five):
            idx=st[i]==name
            m=np.sum(y[st==name,t]);n=sum(st==name)-m
            assert np.sum(idx)==m*n
            allwt[idx]=1/(n+m)
            for val in (0,1):
                u=idx&(h[i]==val)&(h[j]==val)
                mtwt[u]=m*n/(m+n)/2/np.sum(u)
        assert len(i)==[2919,2852][t]and (mtwt>0).sum()==[1369,1302][t]
        for name,wt in [('five',allwt),('fixed',mtwt)]:
            use=wt>0;i1=i[use];j1=j[use];D0=np.sign(x[i1]-x[j1]);wt=wt[use];wt/=wt.sum()
            inps.append((name,t,i1,j1,D0,wt))
    def newfit(inp,pos):
        name,t,i,j,H,ww=inp
        w=ww*row[pos,i]*row[pos,j]
        active=w>0;w=w[active];m=H[active]
        assert abs(w.sum()-1)<1e-10
        cov=m.T@(w[:,None]*m);cov.flat[::119]+=1
        theta=np.linalg.solve(cov,w@m)
        if pos==0:assert np.allclose(theta,spec['w'][names.index(name),t,mask],atol=1e-11,rtol=0)
        if pos in (1,570,7011):
            ids=np.repeat(np.arange(len(x)),row[pos])
            assert len(ids)==173
            Bs={}
            for dr in five:
                I=ids[st[ids]==dr]
                Bs[dr]=(np.sign(x[I,None]-x[None,I]),y[I],I)
            assert np.max(abs(theta-fit(Bs,t,'normal'if name=='five'else 'fixed')[0]))<1e-10
        return theta
    B=boot0(b)
    attr=['W_same','D_same','W_excess','D_excess','S_A','S_P','D_A','D_P','D_joint_correct','D_both_wrong']
    val=np.zeros((N,2,len(attr)))
    for h in range(0,N,70):
        sl=slice(h,min(h+70,N))
        co={(inp[0],inp[1]):np.stack([newfit(inp,k)for k in range(sl.start,sl.stop)])for inp in inps}
        for v,name in enumerate(['five','fixed']):
            for c,k in enumerate(['W','D']):
                i,j=pairs(g,k);H=np.sign(z[i]-z[j]);ww=B[sl,i]*B[sl,j]
                a,p=[vote(co[name,t]@H.T)for t in (0,1)]
                e=stats(a,p,ww,k=='D')
                val[sl,v,c]=e[:,0];val[sl,v,c+2]=e[:,2]
                if c:
                    assert np.all(a*p!=0)
                    for t,direction in enumerate((a,-p)):
                        val[sl,v,6+t]=(((1+direction)*.5)*ww).sum(1)/ww.sum(1)
                    val[sl,v,8]=(((a>0)&(p<0))*ww).sum(1)/ww.sum(1)
                    val[sl,v,9]=(((a<0)&(p>0))*ww).sum(1)/ww.sum(1)
            for t in (0,1):
                for label,(aa,cc)in sets(g,t).items():
                    if label not in ('C0','C1'):continue
                    i=np.repeat(aa,len(cc));j=np.tile(cc,len(aa))
                    d=vote(co[name,t]@np.sign(z[i]-z[j]).T)
                    w=B[sl,i]*B[sl,j]
                    val[sl,v,4+t]+=(.25*(1+d)*w).sum(1)/w.sum(1)
    assert np.allclose(val[:,:,8]+val[:,:,9]+val[:,:,1],1)
    rows=[[a,val[0,0,j],val[0,1,j],*ci(val[:,1,j]-val[:,0,j])]for j,a in enumerate(attr)]
    tab(Q/'17_matched_resampling.csv',['measure','five','matched','difference','q025','q975','usable'],rows)
    arrays(Q/'18_matched_draws.npz',R=row,est=val)
    print(round(time.perf_counter()-tic,1),[(r[0],np.round(r[3:6],4).tolist())for r in rows])
if __name__=='__main__':
    summarize_two()
    reweight()
