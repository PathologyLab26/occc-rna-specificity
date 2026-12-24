from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
globals().update({k:v for k,v in runpy.run_path(str(here/'01_alignment.py')).items()if not k.startswith('__')and k!='main'})

# Aggregation inputs for the offline R verification. Kept out of all sharing folders.
tmp=REV/'04_复核/仅本地_重建输入'
tmp.mkdir(parents=True,exist_ok=True)
for j,(tag,h,U,B) in enumerate(cases):
    if B is None:B=boot(h,2026122310+j)
    x0=z if tag=='primary'else xx['r29'][ii if tag=='rec27'else np.ones(29,bool)][:,mask].astype(float)
    tab(tmp/(tag+'_input.csv'),['profile',*spec['nm'][mask]],[[key,*r]for key,r in zip(h,x0)])
    rows,cols=np.triu_indices(len(h),1)
    tab(tmp/(tag+'_check.csv'),['r','c','a','p'],zip(rows+1,cols+1,U[0,rows,cols],U[1,rows,cols]))
    tab(tmp/(tag+'_mult.csv'),['n'+str(k+1)for k in range(len(h))],B.astype(int))
print(tmp.name,len(list(tmp.glob('*'))))
