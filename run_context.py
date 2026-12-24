"""Offline reconstruction of the post hoc molecular context analyses.
Run only after run.py full or all. Files in sources.csv must be downloaded separately."""
from pathlib import Path
import argparse,os,subprocess,sys,tempfile
from verify import validate,table,compare
path=Path(__file__).resolve().parent
ctx=path/'context'
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--data',type=Path,required=True)
ap.add_argument('--extra',type=Path,required=True)
ap.add_argument('--rscript',default='Rscript')
a=ap.parse_args()
root=a.data.resolve(strict=True);extra=a.extra.resolve(strict=True)
work=path/'local';results=work/'context'
validate('Extra sources',extra,table(ctx/'sources.csv'))
if not (work/'10_独立复核/08_开发重抽计数与估计.npz').is_file():raise RuntimeError('Run the original full or all reconstruction first.')
env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONIOENCODING='utf8')
def run(args,wd=ctx):
 print('running',args[2] if len(args)>2 else args[0],flush=True)
 subprocess.run([str(q)for q in args],cwd=wd,env=env,check=True)
for x in [1,2,3,4,5,6,7,8,11]:
 prog=next(ctx.glob(f'{x:02d}_*.py'))
 print(prog.name,flush=True)
 run([sys.executable,'-B','-u','-X','utf8',prog.name,root,work,results,extra])
if sys.platform.startswith('win'):
 env.update(LANG='en_US.UTF-8',LC_CTYPE='en_US.UTF-8',LC_ALL='en_US.UTF-8')
run([a.rscript,'--vanilla',str(ctx/'09_intervals.R'),'.'],results)
with tempfile.TemporaryDirectory()as location:
 argfile=Path(location)/'paths.txt'
 argfile.write_bytes(('\n'.join(map(str,[root,extra,results,path/'support/features.csv']))+'\n').encode())
 run([a.rscript,'--vanilla','10_validate.R',str(argfile)])
refs=sorted((path/'reference/context').glob('*.csv'))
assert len(refs)==24
exact=sum(compare(f,results/f.name)for f in refs)
print('Context reference CSVs passed',len(refs),'including',exact,'byte-identical files')
