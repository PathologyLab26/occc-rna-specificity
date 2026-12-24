"""Hold external conditional rates constant and replace case counts only."""
from pathlib import Path
import sys,os,csv,io
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *

import openpyxl,hashlib
from collections import Counter
def check(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
def read(source):
    a=source/'Wu_table.xlsx';n=source/'Nish_table.xlsx'
    check(a,'e2cc3bad334c1a1ed2e99bfd1960213af7038c0a9d24715125caf78f6c2a9bc6')
    check(n,'526d9945ecb26fcf9173615c9a131a7786247b8e73473c7d4b60e514fe87fa1e')
    book=openpyxl.load_workbook(a,read_only=True,data_only=True)
    d=list(book['Table S3'].values);book.close()
    assert d[1][10:12]==('ARID1A','PIK3CA') and len({v[0]for v in d[2:]})==82
    assert all(v[2]=='YES'and ((v[1]=='YES'and set(v[10:12])<={'mutation','non-mutation'}) or (v[1]=='NO'and v[10:12]==('NA','NA')))for v in d[2:])
    groups=Counter(''.join('1'if k=='mutation'else'0'for k in v[10:12]) for v in d[2:]if v[1]=='YES')
    nums=[groups[k]for k in c.GRP]
    book=openpyxl.load_workbook(n,read_only=True,data_only=True)
    d=list(book['5'].values);book.close()
    assert d[1][2]=='ARID1A'and d[3][0]=='PIK3CA'and d[2][2:4]==('Mutant','Wild-type') and [r[1]for r in d[3:5]]==['Mutant','Wild-type']
    nn=[d[4][3],d[4][2],d[3][3],d[3][2]]
    assert nums==[17,14,8,30] and nn==[22,14,12,30]
    return nums,nn
def main(source):
    wu,nish=read(source)
    h=y[:,0]+2*y[:,1]
    cases={'external':c.four(g),'development':np.bincount(h).tolist(),'WuS3':wu,'Nishijima5':nish}
    for t in [1,2,3]:
        v=nish.copy();v[0]-=1;v[t]+=1;cases['hypothetical_shift_'+c.GRP[t]]=v
    res=[]
    for j in [0,1]:
        r=ev.run(U,g,j,Bc)[0]
        q=np.stack([r[k]for k in ['C0','C1','B','D']])
        for tag,v in cases.items():
            nums=[v[a]*v[b]for a,b in c.rulegrp(j)]
            wt=np.array(nums)/sum(nums)
            new=wt@q
            if tag=='external':assert np.allclose(new,r['T'])
            res.append([tag,'AP'[j],sum(v),*v,*nums,sum(nums),wt[2],wt[3],*ev.ci(new)[:3],*ev.ci(new-r['T'])[:3]])
            print(tag,'AP'[j],np.round(res[-1][12:],5))
    tab('05_mixes.csv','source rule cases n00 n10 n01 n11 C0_pairs C1_pairs B_pairs D_pairs all_pairs wt_B wt_D T_composition low high change change_low change_high',res)
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(os.environ['OCCC_COUNTS']))
