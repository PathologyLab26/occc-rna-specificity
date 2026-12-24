"""Use the newly reconstructed inputs in the local directory."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'core'))
import core6 as c, eval6 as ev, ridge6 as rr
import numpy as np
out=root.parent/'local'/'sensitivity'
out.mkdir(parents=True,exist_ok=True)
data=c.load(c.IN/'06_仅开发.npz')
spec=c.load(c.DEV/'05_开发规则.npz')
raw=c.load(c.IN/'09_匿名外部RNA.npz')
ext,b=ev.inputs()
g=ext['g'];m=spec['main'];st=data['s'];y=data['y']
assert np.array_equal(data['nm'],spec['nm'])and np.array_equal(data['nm'],raw['nm'])
x=data['x'][:,m];z=raw['s92'][:,m];nm=data['nm'][m]
frozen=spec['w'][0][:,m]
assert m.sum()==118 and spec['names'][0]=='main'
dev={'x':x,'y':y,'s':st,'nm':nm}
blocks=rr.blocks(dev,np.ones(len(x),bool),np.arange(x.shape[1]))
U=ev.preds()[0][0];Bc=ev.boot0(b)
def pairsel(g):
    i,j=np.triu_indices(len(g),1)
    idx=g[i]==g[j]
    return i[idx],j[idx]
def toW(Z,g):
    i,j=pairsel(g)
    return (1+Z[0,i,j]*Z[1,i,j])*.5
def tab(name,head,rows):
    return c.tab(out/name,head.split(),rows)
