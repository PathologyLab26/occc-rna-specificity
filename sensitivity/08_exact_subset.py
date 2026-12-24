"""Exact two-sided relinking calculation after omission of recurrent double-record cases."""
from pathlib import Path
import sys,itertools
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *
def main():
    take=ext['rec']&(ext['gre']!='11')
    h=ext['gre'][take]
    u=ev.preds('r29')[0][0][:,take][:,:,take]
    ns=[np.flatnonzero(h==v)for v in c.GRP[:3]]
    assert list(map(len,ns))==[3,7,3]
    i,j=pairsel(h)
    assert len(i)==27 and np.all(u[:,i,j]!=0)
    obs=int((u[0,i,j]==u[1,i,j]).sum());assert obs==18
    # Enumerate simultaneously and independently by group as a check.
    ways=[list(itertools.permutations(v))for v in ns]
    ref=np.arange(len(h));freq=np.zeros(28,dtype=int);counts=np.array([1])
    for a,choices in zip(ns,ways):
        l,r=np.triu_indices(len(a),1)
        sub=np.array([np.sum(u[0,a[l],a[r]]==u[1,np.array(p)[l],np.array(p)[r]])for p in choices])
        counts=np.convolve(counts,np.bincount(sub,minlength=len(l)+1))
    q=np.concatenate(ns);perms=list(itertools.product(*ways))
    for b0 in range(0,len(perms),5000):
        part=perms[b0:b0+5000]
        arr=np.empty((len(part),len(h)),int);arr[:,q]=np.array([sum(pp,())for pp in part])
        w=np.sum(u[0,i,j]==u[1,arr[:,i],arr[:,j]],axis=1)
        freq+=np.bincount(w,minlength=28)
    n=freq.sum();assert n==181440 and np.array_equal(freq,counts)
    tail=abs(2*np.arange(28)-27)>=abs(2*obs-27)
    z=freq[tail].sum()
    tab('08_exact_subset.csv','same pairs frequency in_two_sided_tail',[[k,27,f,int(tail[k])]for k,f in enumerate(freq)])
    print('Observed, pairs, counts at least as extreme, all, two-sided proportion',obs,len(i),z,n,z/n)
if __name__=='__main__':main()
