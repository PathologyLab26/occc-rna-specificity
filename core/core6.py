"""公共文件读写。UTF-8，检查同名输出，输入只读。"""
from pathlib import Path
import sys,os,csv,io,json,hashlib,datetime,subprocess,math,re,gzip,itertools,tempfile,platform
from collections import Counter,defaultdict
for _n in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[_n]='1'
import numpy as np
import openpyxl
if not __debug__:raise RuntimeError('不能使用 -O')
J=Path(__file__).resolve().parent
Z=J.parent
X=Z/'local'
P=Z
T=V=U=Z/'support'
E=Path(os.environ['OCCC_V6_DISK']).resolve()
PRO=Z/'support'/'features.csv'
IN=X/'01_输入核验'
DEV=X/'02_开发与封存'
BL=X/'03_RNA预测封存'
EV=X/'04_外部评价'
MT=X/'05_标本构成'
RG=X/'06_显微分区'
SC=X/'07_单核与单细胞'
ST=X/'08_空间与图像'
GR=X/'09_图表与报告'
QA=X/'10_独立复核'
GRP=['00','10','01','11']
TARGET=['ARID1A','PIK3CA']
TOL=1e-12
BOOT=2026122216
RAND=2026122217
PERM=2026122218
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def digest(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ck(p,h):
    if digest(p)!=h:raise ValueError('校验未通过 '+str(p))
    return p
def read(p,sep=',',enc='utf-8-sig'):
    with p.open('r',encoding=enc,newline='')as f:return list(csv.DictReader(f,delimiter=sep))
def js(p):return json.loads(p.read_text('utf-8-sig'))
def safe(p,b):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.is_file():
        if digest(p)!=hashlib.sha256(b).hexdigest():raise FileExistsError('与原输出不同。另建结果版本，保留原件 '+str(p))
    else:
        with p.open('xb')as f:f.write(b)
        ck(p,hashlib.sha256(b).hexdigest())
    return p
def fmt(x):
    if x is None:return ''
    if isinstance(x,(float,np.floating)):return float(x)if np.isfinite(x)else ''
    if isinstance(x,np.integer):return int(x)
    return x
def tab(p,h,rows):
    f=io.StringIO(newline='');w=csv.writer(f,lineterminator='\n');w.writerow(h)
    for r in rows:
        assert len(r)==len(h),(len(r),len(h),str(r)[:90])
        w.writerow([fmt(i)for i in r])
    return safe(p,f.getvalue().encode('utf-8-sig'))
def savej(p,v):return safe(p,(json.dumps(v,indent=2,ensure_ascii=False,allow_nan=False,default=lambda v:v.tolist())+'\n').encode())
def arrays(p,**kw):
    f=io.BytesIO()
    assert all(np.asarray(v).dtype.kind!='O' for v in kw.values())
    np.savez_compressed(f,**kw)
    return safe(p,f.getvalue())
def load(p):
    with np.load(p,allow_pickle=False)as z:return {x:z[x] for x in z.files}
def rel(p):return p.relative_to(Z).as_posix()
def seal(p,files,desc):
    v={rel(q):digest(q)for q in sorted(set(files))}
    if p.exists():
        old=js(p);assert old['hash']==v and old['说明']==desc;return p
    return savej(p,{'时间':now(),'说明':desc,'hash':v})
def check(p):
    u=js(p)
    for n,h in u['hash'].items():ck(Z/n,h)
    return u['时间']
def accept():return {r['relative_path']:r for r in read(T/'inputs.csv')}
def source(i,txt,verify=True):
    k=[rel for rel in accept() if rel.startswith(f'{i:02d}_') and txt in Path(rel).name]
    assert len(k)==1,k
    z=E/k[0];r=accept()[k[0]]
    assert z.stat().st_size==int(r['file_bytes'])
    return ck(z,r['observed_SHA256'])if verify else z
def xls(p,sheet=0):
    b=openpyxl.load_workbook(p,read_only=True,data_only=True)
    try:return list((b.worksheets[sheet]if type(sheet)is int else b[sheet]).values)
    finally:b.close()
def ft():return read(ck(PRO,'077799d085f1373b1a55a25935c23044e551602383bf6624108d122f2f373e03'))
def rscript(script,args=(),inp=None):
    env=os.environ.copy()
    # R on Windows needs a UTF-8 locale for paths containing non-ASCII text.
    if os.name=='nt':
        env.update(LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',LC_CTYPE='en_US.UTF-8')
    exe=env.get('RSCRIPT','Rscript')
    p=subprocess.run([exe,'--vanilla',str(script),*map(str,args)],input=inp,capture_output=True,env=env)
    if p.returncode:raise RuntimeError(p.stderr.decode('utf8','replace')[:1200])
    return p.stdout,p.stderr.decode('utf8','replace').strip()
def four(g):return [int(np.sum(np.asarray(g)==x)) for x in GRP]
def vote(v):return np.where(v>TOL,1,np.where(v<-TOL,-1,0)).astype('i1')
def rulegrp(t):return [(1+t,0),(3,2-t),(3,0),(1+t,2-t)]
def pairidx(n):return np.triu_indices(n,1)
