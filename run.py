"""Rebuild the analyses from the original public files. No network writes or downloads."""
from pathlib import Path
import sys,os,argparse,subprocess,shutil,time,hashlib
base=Path(__file__).resolve().parent
def run(group,n,*args):
    path=next((base/group).glob(f'{n:02d}_*.py'))
    t=time.perf_counter()
    print(f'Running {group}/{path.name}',flush=True)
    subprocess.run([sys.executable,'-B','-X','utf8','-u',str(path),*args],cwd=base,check=True)
    print(f'Done {group}/{n:02d} in {time.perf_counter()-t:.1f}s',flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',choices=['primary','full','simulation','sensitivity','distributions','all','tissue','checks'])
    parser.add_argument('--data',type=Path,help='Source directory with the relative paths in support/inputs.csv.')
    parser.add_argument('--counts',type=Path,help='Directory with Wu_table.xlsx and Nish_table.xlsx for distributions.')
    parser.add_argument('--rscript',type=Path,help='Rscript or Rscript.exe. Defaults to the system path.')
    opt=parser.parse_args()
    os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',PYTHONIOENCODING='utf8')
    if opt.data:os.environ['OCCC_V6_DISK']=str(opt.data.resolve(strict=True))
    if opt.counts:os.environ['OCCC_COUNTS']=str(opt.counts.resolve(strict=True))
    if opt.rscript:os.environ['RSCRIPT']=str(opt.rscript.resolve(strict=True))
    s=opt.task
    if s!='simulation' and not os.getenv('OCCC_V6_DISK'):parser.error('--data is required')
    if s in ['all','distributions'] and not os.getenv('OCCC_COUNTS'):parser.error('--counts is required')
    if s in ['primary','full','all','sensitivity'] and not os.getenv('RSCRIPT')and not shutil.which('Rscript'):parser.error('Set --rscript')
    if s in ['primary','full','all']:
        for n in [1,2,3,4,5,6,7,9,10,27,49]:run('core',n)
    if s in ['full','all']:
        for n in [28,38,39]:run('core',n)
        for n in [1,2,3,4,7]:run('shared_choices',n)
    if s in ['checks','all']:
        run('core',8)
        run('shared_choices',5)
        subprocess.run([os.getenv('RSCRIPT','Rscript'),'--vanilla',str(base/'shared_choices'/'06_check.R'),str(base/'local')],check=True)
        subprocess.run([sys.executable,'-B','-X','utf8',str(base/'scorer'/'check_scorer.py')],check=True)
    if s in ['sensitivity','all']:
        for n in [2,3,4,6,7,8]:run('sensitivity',n)
    if s in ['all','distributions']:run('sensitivity',5)
    if s in ['simulation','all']:
        run('simulation',25)
        run('sensitivity',1)
    if s in ['all','tissue']:
        for n in range(11,23):run('core',n)
        for n in [19,21]:run('core',n,'--oc')
        run('core',25)
    print('Completed',s)
if __name__=='__main__':main()
