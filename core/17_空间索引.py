"""图像区仅保存位置和质控掩码。外测表达另存，不在此计算Z。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spatial6 import *
def ovdata():
    import h5py
    with h5py.File(io.BytesIO(source(13,'.h5').read_bytes()),'r')as f:
        m=f['matrix']
        for t in ['indices','indptr','data','shape','barcodes','features/id','features/name']:
            assert isinstance(m.get(t,getlink=True),h5py.HardLink)and not m[t].is_virtual and m[t].external is None
        dec=lambda s:[v.decode()for v in m[s][:]]
        bars=dec('barcodes');feat=list(zip(dec('features/id'),dec('features/name')))
        nm,ix=select(feat,['ESR2','GNAS','KRT18'])
        ngenes,n=m['shape'][:].astype(int);r=m['indices'][:].astype(np.int64);val=m['data'][:].astype(np.int64)
        col=np.repeat(np.arange(n),np.diff(m['indptr'][:].astype(np.int64)))
        assert val.min()>=0
        tot=np.bincount(col,weights=val,minlength=n).astype(np.int64)
        ng=np.bincount(np.unique(col*ngenes+r)//ngenes,minlength=n)
        ix0=np.full(ngenes,-1,int);ix0[ix]=np.arange(len(ix));keep=ix0[r]>=0;x=np.zeros((n,len(nm)),np.int64)
        np.add.at(x,(col[keep],ix0[r[keep]]),val[keep])
        return save_geo('OV511',bars,nm,x,tot,ng,assets(None,'OV511'))
stats=[]
for idx,targets in [(8,MO),(13,['OV511']),(10,AU),(11,JP)]:
    if idx==13:
        stats.append(ovdata());continue
    with tarfile.open(source(idx,'RAW.tar'),'r:')as tar:
        for c in targets:
            def unpack(name):return gzip.decompress(part(tar,c,name).read()).decode().splitlines()
            bars=unpack('barcodes.tsv.gz')
            ft0=[s.split('\t')for s in unpack('features.tsv.gz')]
            missing=tuple('CDKN2A CIC EWSR1 IDH1 USP6'.split())if idx==11 else True
            nm,x,tot,ng,_=mtx(ft0,part(tar,c,'matrix.mtx.gz'),missing)
            stats.append(save_geo(c,bars,nm,x,tot,ng,assets(tar,c)))
tab(ST/'01_空间点与几何.csv',['标本','公开号','人审','组织点','质控点','分子块','预留块','边长','完整窗','三窗可用','图像块','三窗块','读入行','PNG指纹'],stats)
seal(ST/'02_几何指纹.json',[J/'17_空间索引.py',J/'spatial6.py',J/'matrix6.py',J/'tissue6.py',ST/'01_空间点与几何.csv',*GEO.glob('*.npz')],'组织坐标和预定质控。仅匹配图像，未用外测Z。')
seal(ST/'03_计数指纹.json',list(COUNTS.glob('*.npz')),'空间原始计数与总数，未计算名古屋Z。')
