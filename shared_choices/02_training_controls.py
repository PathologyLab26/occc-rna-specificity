from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
globals().update({k:v for k,v in runpy.run_path(str(here/'01_alignment.py')).items()if not k.startswith('__')and k!='main'})

def meanr(X):
    # 0-based and 1-based average ranks map to [-1,1] identically.
    return np.sign(X[:,:,None]-X[:,None,:]).sum(2)/(X.shape[1]-1)
def ownrule(X):
    v=meanr(X)
    return v[:,None,:]-v[None,:,:]
def calculate(tt,features):
    m=vote((features.reshape(-1,118)@tt.T).reshape(*features.shape[:2],2)).transpose(2,0,1)
    assert (m==-m.transpose(0,2,1)).all()
    return m
def summary(V,h):
    pieces=[]
    for t in range(2):
        nums=[];wins=[]
        for k,(a,c)in sets(h,t).items():
            arr=(1.+V[t][np.ix_(a,c)])/2
            nums.append(arr.size);wins.append(arr.sum())
        parts=np.array(wins)/np.array(nums)
        pieces.extend([sum(wins)/sum(nums),parts[:2].mean(),parts[3]])
    for k in ('D','W'):
        i,j=pairs(h,k)
        rate,center,exc=stats(*V[:,i,j],np.ones(len(i)),k=='D')
        pieces.extend([rate,exc])
    return pieces
def main():
    # Same training labels and source weights, single-specimen rank comparator.
    B=blocks(dev,np.ones(len(x),bool),mask)
    rB={k:(ownrule(x[idx]),yy,idx)for k,(_,yy,idx)in B.items()}
    wu=np.array([fit(rB,t)[0]for t in [0,1]])
    assert abs(meanr(x).sum(1)).max()<1e-12
    tab(Q/'06_rank_weights.csv',['symbol','A','P'],[[k,*v]for k,v in zip(spec['nm'][mask],wu.T)])
    head=['T_A','S_A','D_A','T_P','S_P','D_P','D_same','D_excess','W_same','W_excess']
    fixed=[];alt=[];difs=[];site=[]
    for j,(tag,h,U,b0)in enumerate(cases):
        if b0 is None:b0=boot(h,2026122310+j)
        x2=z if tag=='primary'else xx['r29'][ii if tag=='rec27'else np.ones(29,bool)][:,mask].astype(float)
        Wfeat=ownrule(x2)
        V=calculate(wu,Wfeat)
        scal=meanr(x2)@wu.T
        assert np.array_equal(V,vote(scal[:,None,:]-scal[None,:,:]).transpose(2,0,1))
        checks={}
        for method,pr in [('frozen',U),('rank',V)]:
            fixed.append([tag,method,*summary(pr,h)])
            tst={}
            for t in range(2):
                out=run(pr,h,t,b0)[0]
                for k in ['T','S','D']:tst[k+'_'+'AP'[t]]=out[k]
            for k in ['D','W']:
                a=vals(pr,h,k,b0)[1];tst[k+'_same']=a[:,0];tst[k+'_excess']=a[:,2]
            assert np.allclose([tst[k][0]for k in head],fixed[-1][2:])
            checks[method]=tst
            for k in head:alt.append([tag,method,k,*ci(tst[k])])
        for k in head:difs.append([tag,k,*ci(checks['rank'][k]-checks['frozen'][k])])
    tab(Q/'07_rank_vs_frozen.csv',['series','method',*head],fixed)
    tab(Q/'08_rank_summary.csv',['series','method','metric','point','lo','hi','n'],alt)
    tab(Q/'09_rank_delta.csv',['series','metric','rank_minus_original','lo','hi','n'],difs)
    print('scalar comparator',fixed[:2])
    rng=np.random.default_rng(PERM)
    R=1000
    hold=load(DEV/'09_千轮联合置换.npz')
    coefs=[]
    for rep in range(R):
        perm={k:rng.permutation(len(r[1]))for k,r in B.items()}
        coefs.append([fit(B,t,perm=perm)[0]for t in [0,1]])
        if rep in [0,10,50,101,503,798,999]:
            import ridge6
            _,vv,_=ridge6.calc(B,perm=perm)
            assert np.allclose(vv,hold['sim'][rep],equal_nan=True)
    ww=np.array(coefs)
    rows=[];raw=[]
    for tag,h,U,b0 in cases:
        x2=z if tag=='primary'else xx['r29'][ii if tag=='rec27'else np.ones(29,bool)][:,mask].astype(float)
        DD=np.sign(x2[:,None,:]-x2[None,:,:])
        w0=spec['w'][0][:,mask]
        assert np.array_equal(calculate(w0,DD),U)
        ref=np.array(summary(U,h))
        draws=np.array([summary(calculate(cc,DD),h)for cc in ww])
        raw.extend([[tag,n+1,*line]for n,line in enumerate(draws)])
        for j,k in enumerate(head):
            v=draws[:,j];high=int((v>=ref[j]-1e-12).sum())
            rows.append([tag,k,ref[j],*np.quantile(v,[.025,.5,.975]),high,(1+high)/(R+1)])
    tab(Q/'10_joint_training_permutations.csv',['series','metric','observed','q025','median','q975','atleast','upper_reference'],rows)
    tab(Q/'11_permutation_draws.csv',['series','round',*head],raw)
    print('empirical null',[(r[0],r[1],list(np.round(r[2:6],4)),r[-2])for r in rows if r[1].endswith('excess')])
if __name__=='__main__':main()
