from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
globals().update({k:v for k,v in runpy.run_path(str(here/'01_alignment.py')).items()if not k.startswith('__')and k!='main'})

out=[]
for tag,h,U,b0 in cases:
    v=[];nums=[];n=[];people=[]
    for k in GRP:
        i,j=pairs(h,k);v.append(np.mean(U[0,i,j]==U[1,i,j]));nums.append(len(i));n.append(sum(h==k))
        for a in np.flatnonzero(h==k):
            cohort=(h==k)&(np.arange(len(h))!=a)
            people.append(np.mean(U[0,a,cohort]==U[1,a,cohort]))
    assert np.isclose(np.mean(people),np.average(v,weights=n))
    for label,w in [('pair',nums),('patient',n),('profile',[1]*4),('omit11',[num*(grp!='11')for grp,num in zip(GRP,nums)]),('single_groups',[num*(grp in ('10','01'))for grp,num in zip(GRP,nums)])]:
        res=np.average(v,weights=w)
        out.append([tag,label,sum(nn for nn,u in zip(n,w)if u>0),sum(nn for nn,u in zip(nums,w)if u>0),res])
tab(Q/'19_profile_weights.csv',['series','weight','people','pairs','W_rate'],out)
print([(t,k,p,d,float(round(u,4)))for t,k,p,d,u in out][:10])
ss=read(Q/'05_heldout_sites.csv');sy=[]
for label in ['W','D']:
    info=[r for r in ss if r['comparison']==label and int(r['pairs'])>0]
    sy.append([label,len(info),sum(int(r['participants'])for r in info),sum(int(r['pairs'])for r in info),np.mean([float(r['same_rate'])for r in info]),np.mean([float(r['excess'])for r in info])])
tab(Q/'20_held_out_equal.csv',['contrast','sites','people','pairs','equal_site_rate','equal_site_excess'],sy)
print(sy)
