"""Do the two training methods have the same permutation reference?"""
from pathlib import Path
import sys,os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *
from collections import Counter

def main():
    rng=np.random.default_rng(c.PERM)
    five={k:v for k,v in blocks.items()if len(set(map(tuple,v[1])))==4}
    assert len(five)==5 and sum(len(p[1])for p in five.values())==173
    v0={k:Counter(map(tuple,r[1])) for k,r in blocks.items()}
    i,j=pairsel(g)
    extdelta=np.sign(z[i]-z[j])
    assert len(i)==1103
    def Wof(bl,scheme,perm):
        w=np.stack([rr.fit(bl,t,scheme,perm=perm)[0] for t in (0,1)])
        v=c.vote(extdelta@w.T)
        return (1+np.prod(v,axis=1)).mean()*.5
    rows=[]
    for r in range(1001):
        perm=None if not r else {k:rng.permutation(len(v[1]))for k,v in blocks.items()}
        if perm:
            for k,v in blocks.items():assert Counter(map(tuple,v[1][perm[k]]))==v0[k]
        a=Wof(blocks,'normal',perm);b0=Wof(five,'normal',perm);m0=Wof(five,'fixed',perm)
        rows.append([r,a,b0,m0,m0-b0])
    Z=np.array(rows)
    names='round W197 W173_normal W173_matched difference'
    assert np.allclose(Z[0,1:]*1103,[800,783,677,-106])
    assert np.isclose(np.median(Z[1:,1]),.5947,atol=.00005)
    assert (Z[1:,1]>=Z[0,1]).sum()==5
    tab('07_same_source_permutations.csv',names,rows)
    s=[]
    for l,k in enumerate(names.split()[1:],1):
        s.append([k,Z[0,l],*np.quantile(Z[1:,l],[.025,.5,.975])])
        print(k,np.round(np.array(s[-1][1:])*100,4))
    tab('07_same_source_summary.csv','method observed q025 median q975',s)
if __name__=='__main__':main()
