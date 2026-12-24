"""Checks and descriptive estimates for the two original questions."""
from pathlib import Path
import sys,os,csv,io
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *

def main():
    # Conditional on the frozen pair decisions and development cohort.
    vari=[];checked=[];part=[]
    for t,tar in enumerate('AP'):
        res,det=ev.run(U,g,t,Bc)
        for name in ['C0','C1','B','S','T','D','X','S-X','T-D']:
            a=.025 if name in ('S','D') else .05
            checked.append([tar,'main',name,1-a,*ev.ci(res[name],a)])
        for nm,sub in [('TP53_unrecorded',~ext['tp']),('without_COEUR',None),('lambda0.1',None),('lambda10',None)]:
            if sub is None:
                p,names=ev.preds();tm=p[names.index(nm if nm!='without_COEUR'else 'noCOEUR')]
            else:tm=U
            r,ss=ev.run(tm,g,t,Bc,keep=sub)
            for k in ('S','D'):checked.append([tar,nm,k,.95,*ev.ci(r[k])])
            print(tar,nm,'D',ss[3][:7])
        a0,a1=ev.sets(g,t)['D']
        v=(U[t][np.ix_(a0,a1)]+1.)/2
        assert not np.any(v==.5)
        m,n=v.shape;p=v.mean();r=v.mean(1)-p;h=v.mean(0)-p
        e=v-r[:,None]-h[None,:]-p
        assert abs(e.mean(0)).max()<1e-12 and abs(e.mean(1)).max()<1e-12
        v1=(r*r).mean()/m;v2=(h*h).mean()/n;v3=(e*e).mean()/(m*n)
        ref=p*(1-p)/(m*n);exact=v1+v2+v3
        assert abs(ref-(v1/n+v2/m+v3))<1.e-12
        empir=res['D'][1:].var(ddof=1)
        assert abs(exact/empir-1)<.06
        vari.append([tar,m,n,n,m,n*m,p,v1,v2,v3,ref,exact,empir,np.sqrt(ref),np.sqrt(exact),np.sqrt(empir),exact/ref,p*(1-p)/exact])
        for pars in det:
            nm,nt,nc,size,w,ties,wrong,rate=pars[:8]
            wt=size/sum(q[3]for q in det)
            part.append([tar,nm,nt,nc,size,w,ties,rate,wt,100*wt*(rate-p)])
            assert ties==0
        assert abs(sum(q[-1] for q in part[-4:])-100*(res['T'][0]-p))<1.e-12
    tab('03_information.csv','rule target_only_n other_only_n degree_target degree_other pairs D var_rows var_cols var_interaction var_naive var_product var_emp se_naive se_product se_emp variance_ratio equivalent_binary_trials',vari)
    tab('03_recheck.csv','rule model measure level value low high valid',checked)
    tab('03_decomposition.csv','rule stratum n_target n_control pairs wins ties concordance weight contribution_pp',part)
    print('information',np.round(np.array([a[12:]for a in vari]),5))
    # Equal and within-stratum pair weighting on identical eligible held-out sources.
    counts,rates,co=rr.calc(blocks)
    bysite=[];totals=[]
    for t,tar in enumerate('AP'):
        for k,nm in [(5,'S'),(3,'D')]:
            ok=np.isfinite(rates[t,:,k])
            nl=[0,1]if nm=='S'else[3];acc=[]
            for j in nl:
                h=counts[t,ok,j]
                for site,vals in zip(np.array(list(blocks))[ok],h):bysite.append([tar,nm,site,('C0','C1','B','D')[j],*vals])
                vals=h[:,:3].sum(0)
                acc.append([*vals,(vals[1]+.5*vals[2])/vals[0]])
            if len(acc)==1:acc.append([None]*4)
            row=[tar,nm,ok.sum(),rates[t,ok,k].mean(),np.mean([k[-1]for k in acc if k[-1]!=None]),*acc[0],*acc[1]]
            totals.append(row);print(row)
    tab('03_weighting.csv','rule metric sources equal pair_weighted n1 wins1 ties1 rate1 n2 wins2 ties2 rate2',totals)
    tab('03_eligible_sources.csv','rule metric source stratum pairs wins ties errors rate',bysite)
    # No duplicate pairs within groups. Recurrent cases with interpretable labels only.
    sel=ext['rec'];group=ext['gre'][sel];u=ev.preds('r29')[0][0][:,sel][:,:,sel]
    i,j=pairsel(group);v=toW(u,group)
    tot=[]
    for a in ['all',*c.GRP,'without_double']:
        mask=(group[i]!='11' if a=='without_double'else group[i]==a if a!='all'else np.ones(len(i),bool))
        tot.append([a,len(set(i[mask])|set(j[mask])),mask.sum(),v[mask].sum(),v[mask].mean()])
    print(tot);assert tot[-1][2:4]==[27,18.]
    tab('03_recurrence.csv','group participants pairs same W',tot)
if __name__=='__main__':main()
