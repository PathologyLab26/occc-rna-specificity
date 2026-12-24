"""After run.py all and run_context.py, reconstruct the additional checks."""
from pathlib import Path
import argparse,sys,subprocess,os
from verify import compare,validate,table
if not __debug__:raise RuntimeError('Python assertions required')
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--data',type=Path,required=True)
args=ap.parse_args()
dat=args.data.resolve(strict=True);wk=root/'local';out=wk/'review';support=root/'support'
validate('Source files',dat,table(support/'inputs.csv'))
assert (wk/'10_独立复核/08_开发重抽计数与估计.npz').exists() and (wk/'context/24_target_exclude.csv').is_file()
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONIOENCODING='utf8')
for n in range(1,6):
 f=next((root/'review').glob('%02d_*.py'%n))
 print(f.name,flush=True)
 a=[sys.executable,'-B','-u','-X','utf8',f,out]
 if n>1:a.extend([dat,wk,wk/'context',support])
 subprocess.run(list(map(str,a)),cwd=root,env=env,check=True)
refs=sorted((root/'reference/review').glob('*.csv'))
assert len(refs)==17
exact=sum(compare(f,out/f.name)for f in refs)
print('Additional CSVs passed',len(refs),'including',exact,'byte-identical files')
