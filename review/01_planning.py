"""Direct comparison only. Design scenarios, never fitted to patient data.
python 01_planning.py output_folder      (NumPy, Python 3.12)
"""
from pathlib import Path
import math,sys,os,csv,io,time,itertools
os.environ['OPENBLAS_NUM_THREADS']='4'
os.environ['MKL_NUM_THREADS']='4'
os.environ['OMP_NUM_THREADS']='4'
import numpy as np
from functools import lru_cache
n,m,L,r=19,14,59,.35
N,M,B,seed=3000,100,10000,2026122318
qs=[.50,.60,.65,.70,.75,.80]
signs=np.arange(-L,L+1,2)
counts=np.arange(L+1)
coef=np.array([math.comb(L,k) for k in range(L+1)],float)
@lru_cache(None)
def nodes(k):
    z,w=np.polynomial.hermite.hermgauss(k)
    return z*math.sqrt(2),w/math.sqrt(math.pi)
def mass(d,k):
    z,w=nodes(k)
    x=(d+math.sqrt(2*r)*z)/math.sqrt(2*(1-r))
    p=np.array([.5*math.erfc(-t/math.sqrt(2)) for t in x])[:,None]
    y=w@(coef*p**counts*(1-p)**(L-counts))
    assert abs(y.sum()-1)<1e-10
    return y
def calibrate(qa,qp,c):
    # Signs are expressed in each target's CORRECT orientation.
    arr=signs[:,None]-c*signs[None,:]
    assert not np.any(arr==0)
    kernel=(arr>0).astype(float)
    def f(d,k=260):
        a,b=mass(d[0],k),mass(d[1],k)
        return np.array([a@(kernel@b)-qa,b@(kernel@a)-qp])
    d=np.zeros(2)
    for _ in range(18):
        g=f(d)
        if abs(g).max()<1e-11:break
        J=np.array([(f(d+h)-f(d-h))/.0002 for h in np.eye(2)*.0001]).T
        d-=np.linalg.solve(J,g)
    assert abs(f(d)).max()<1.e-9 and abs(f(d,210)).max()<2e-6
    return d
def cohort(no,c,qa,qp):
    da,dp=calibrate(qa,qp,c)
    dat=np.random.default_rng([seed,no,0])
    bt=np.random.default_rng([seed,no,1])
    summary=[]
    for h in range(N//M):
        def block(d):
            x=math.sqrt(r)*dat.normal(size=(M,n+m,1))+math.sqrt(1-r)*dat.normal(size=(M,n+m,L))
            x[:,:n]+=d
            return 2*np.count_nonzero(x[:,:n,None,:]>x[:,None,n:,:],axis=3)-L
        u,v=block(da),block(dp)
        z=np.stack((u-c*v>0,v-c*u>0),axis=1).reshape(2*M,-1).astype('f')
        a=bt.multinomial(n,[1/n]*n,size=B).astype('f')
        b=bt.multinomial(m,[1/m]*m,size=B).astype('f')
        w=(a[:,:,None]*b[:,None,:]).reshape(B,n*m)
        y=z@w.T
        assert np.array_equal(y[0],((a@z[0].reshape(n,m))*b).sum(1))
        # The linear percentile is interpolated on the integer scale.
        pos=np.array([.0125,.9875])*(B-1);j=pos.astype(int);f=pos-j
        chk=np.quantile(y[:2].astype(float),[.0125,.9875],axis=1,method='linear')
        y.partition([j[0],j[0]+1,j[1],j[1]+1],axis=1)
        ci=np.stack([y[:,i].astype(float)*(1-t)+y[:,i+1].astype(float)*t for i,t in zip(j,f)])
        assert np.allclose(ci[:,:2],chk,rtol=0,atol=1e-8)
        lo,hi=ci.reshape(2,M,2)/(n*m)
        ok=(lo>.5)&(hi>lo)
        summary.append([*z.mean(1,dtype=float).reshape(M,2).mean(0),*ok.mean(0),ok.all(1).mean(),(hi==lo).any(1).mean()])
    mat=np.array(summary)
    vals=mat.mean(0)
    assert np.max(abs(vals[:2]-[qa,qp]))<.011
    return [no,n,m,c,qa,qp,N,B,M,da,dp,*vals,mat[:,4].std(ddof=1)/math.sqrt(N//M)]
def main(out):
    global n,m
    out.mkdir(parents=True,exist_ok=True)
    start=time.perf_counter()
    head='scenario nA nP cross true_A true_P trials boots batch shift_A shift_P mean_A mean_P pass_A pass_P pass_both any_degenerate batch_se'.split()
    rows=[]
    scenarios=[(x,x,c,.65,.65) for x in [50,60,70,80,90,100,110,120] for c in [-.25,.25]]+[(19,14,c,q,q)for q in [.825,.85,.875,.90,.925]for c in [-.25,.25]]
    for num,(n,m,c,qa,qp) in enumerate(scenarios,101):
        path=out/('cell_%02d.csv'%num)
        if path.is_file():
            raw=list(csv.reader(io.StringIO(path.read_text('utf-8-sig'))))
            assert raw[0]==head and len(raw)==2
            row=list(map(float,raw[1]));assert row[:9]==[num,n,m,c,qa,qp,N,B,M]
        else:
            row=cohort(num,c,qa,qp);assert len(row)==len(head)
            with path.open('x',encoding='utf8',newline='') as f:csv.writer(f).writerows([head,row])
        rows.append(row)
        if num%6==0 or qa==qp:print(num,c,qa,qp,round(row[15],5),round(row[17],5),round(time.perf_counter()-start,1),flush=True)
    s=io.StringIO(newline='');csv.writer(s).writerows([head,*rows])
    dest=out/'01_planning.csv'
    if not dest.exists():dest.write_bytes(s.getvalue().encode('utf8'))
    assert dest.read_bytes()==s.getvalue().encode('utf8')
if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'local'/'review')