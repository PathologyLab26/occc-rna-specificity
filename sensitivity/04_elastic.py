"""Rank-based elastic net sensitivity analysis. No holdout outcomes supplied to R."""
from pathlib import Path
import sys,os,csv,io
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *

import tempfile,subprocess,shutil
def main():
    with tempfile.TemporaryDirectory(prefix='occc_en_')as f:
        d=Path(f)
        train=np.column_stack([np.unique(st,return_inverse=True)[1]+1,y,x])
        for a,n in [(train,'training'),(z,'evaluation')]:
            np.savetxt(d/(n+'.csv'),a,delimiter=',',header=','.join('v'+str(i)for i in range(a.shape[1])),comments='')
        rbin=os.getenv('RSCRIPT') or shutil.which('Rscript') or 'Rscript'
        shutil.copy2(Path(__file__).resolve().with_name('elastic.R'),d/'elastic.R')
        env=os.environ.copy();env.update(LANG='C',LC_ALL='C',LC_CTYPE='C')
        run=subprocess.run([rbin,'--vanilla','elastic.R','.'],cwd=f,capture_output=True,env=env)
        print(run.stderr.decode('utf8','replace'))
        run.check_returncode()
        co=np.loadtxt(d/'coeff.csv',delimiter=',')
    assert co.shape==(4,125)
    tab('04_en_weights.csv','rule selection penalty deviance cvse nonzero intercept '+' '.join(nm),co.tolist())
    ranks=np.sign(z[:,:,None]-z[:,None,:]).sum(2)/117.
    vals={'main':U}
    for i,l in enumerate(['min','1se']):
        subset=co[co[:,1]==i]
        assert np.array_equal(subset[:,0],[1,2])
        lp=ranks@subset[:,7:].T+subset[:,6]
        v=c.vote(lp[:,None,:]-lp[None,:,:]).transpose(2,0,1)
        vals[l]=v
        for t in range(2):
            pos=g.view('<U1').reshape(len(g),2)[:,t]=='1'
            vals0=lp[:,t]
            pair=vals0[pos,None]-vals0[~pos][None,:]
            auc=np.mean((c.vote(pair)+1.)*.5)
            assert abs(ev.run(v,g,t,Bc[:1])[0]['T'][0]-auc)<1e-12
    res=[];refs={}
    for name,v in vals.items():
        i,j=pairsel(g)
        s=toW(v,g);w=np.vstack([np.column_stack([(a[:,i]*a[:,j])@s,(a[:,i]*a[:,j]).sum(1)])for a in np.array_split(Bc,32)])
        stats={'W':w[:,0]/w[:,1]}
        for t,tar in enumerate('AP'):
            r,parts=ev.run(v,g,t,Bc)
            for k in ('T','S','D'):stats[tar+'_'+k]=r[k]
        for k,v0 in stats.items():
            if name=='main':refs[k]=v0
            res.append([name,k,*ev.ci(v0),*ev.ci(v0-refs[k])[:3]])
        print(name,{k:round(v[0],4)for k,v in stats.items()},'ties',[(v[t][np.triu_indices(len(g),1)]==0).sum()for t in range(2)])
    tab('04_en_summary.csv','rule measure estimate lo95 hi95 valid difference_vs_main diff_lo95 diff_hi95',res)
if __name__=='__main__':main()
