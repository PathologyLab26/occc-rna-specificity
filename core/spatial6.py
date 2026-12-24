from matrix6 import *
import zipfile
from PIL import Image
GEO=ST/'01_窗口与索引';COUNTS=ST/'02_原位计数';IMG=ST/'03_冻结特征';TRA=ST/'04_图像训练';PRED=ST/'05_图像预测';CHK=ST/'06_图像评价';MOL=ST/'07_实测空间'
metadata=read(T/'空间按片重核可用块数.csv')
lookup={r['编号']:r['样本']for r in metadata};lookup['OV511']='OV511'
AU=[k for k in lookup if k.startswith('AU_')]
JP=[k for k in lookup if k.startswith('JP_')]
MO=[k for k in lookup if k.startswith('Mori_')]
OC=MO+['OV511']
refgeom={r['样本']:r for r in read(T/'空间数据可配对与几何资格.csv')}
qcref={r['accession']:r for r in read(T/'image_hashes.csv')}
qcuser={r['accession']:r['rating'] for r in read(T/'review.csv')}
qcm={k:qcuser.get(v,'无人审记录')for k,v in lookup.items()}
assert [s for s,v in qcm.items()if v=='图像质量受限']==['JP_Patient1','JP_Patient4']
def part(tar,c,end):
    q=[k for k in tar.getnames()if Path(k).name.startswith(lookup[c]+'_')and k.endswith(end)]
    assert len(q)==1,(c,end,q)
    return tar.extractfile(q[0])
def assets(tar,c):
    if c=='OV511':
        return [source(13,h).read_bytes()for h in ['tissue_positions.csv','scalefactors_json.json','tissue_hires_image.png']]
    suf=['tissue_positions_list.csv','scalefactors_json.json','tissue_hires_image.png']
    if c in AU:
        with zipfile.ZipFile(io.BytesIO(part(tar,c,'spatial.zip').read()))as z:
            return [z.read(next(t for t in z.namelist()if '__MACOSX'not in t and t.endswith(h)))for h in suf]
    return [gzip.decompress(part(tar,c,h+'.gz').read())for h in suf]
def get_image(c):
    if c=='OV511':p=assets(None,c)[2]
    else:
        with tarfile.open(source(10 if c in AU else 11 if c in JP else 8,'RAW.tar',False),'r:')as tar:p=assets(tar,c)[2]
    v=Image.open(io.BytesIO(p)).convert('RGB')
    assert hashlib.sha256(p).hexdigest()==load(GEO/(c+'.npz'))['sha'].item()
    return v
def geo(pos,j,png,bar,good,c):
    h0=hashlib.sha256(png).hexdigest()
    if lookup[c]in qcref:assert h0==qcref[lookup[c]]['PNG_SHA256']
    with Image.open(io.BytesIO(png))as img:w,h=img.size;img.verify()
    scale=json.loads(j)['tissue_hires_scalef']
    rows=list(csv.reader(io.StringIO(pos.decode('utf-8-sig'))));pos0={};loc={};idx={k:i for i,k in enumerate(bar)}
    if not rows[0][1].isdigit():rows=rows[1:]
    for k,t,r,m,y,x in rows:
        ij=int(r),int(m);assert ij not in pos0
        pos0[ij]=np.array([float(x)*scale,float(y)*scale])
        if int(t)and k in idx:loc[ij]=idx[k]
    assert len(loc)==len(set(loc.values()))==len(bar)
    rad=round(np.median([np.linalg.norm(v-pos0[r,m+2])for (r,m),v in pos0.items()if (r,m+2)in pos0]))
    rc=np.array(sorted(loc,key=loc.get));xy=np.stack([pos0[tuple(k)]for k in rc])
    px=np.rint(xy).astype(int);fw=np.all((px>=rad)&(px<=np.array([w,h])-rad),1)
    left=np.array([loc.get((r,k-10),-1)for r,k in rc]);right=np.array([loc.get((r,k+10),-1)for r,k in rc])
    tri=fw&(left>=0)&(right>=0)&fw[left]&fw[right]
    coords=rc//[6,12]
    return dict(rc=rc,xy=xy,rad=rad,wh=[w,h],full=fw,tri=tri,left=left,right=right,coord=coords,qc=good,sha=h0)
def grid(z,kind='mol'):
    keep=z['qc'].copy()
    if kind!='mol':keep&=z[kind]
    ix=np.flatnonzero(keep)
    bins,ind,count=np.unique(z['coord'][ix],return_inverse=True,return_counts=True,axis=0)
    good=count>=6
    return bins[good],[ix[ind==k]for k in np.where(good)[0]]
def block(c,kind='mol',data=None):
    z=load(GEO/(c+'.npz'));bins,where=grid(z,kind)
    if data is None:data=load(COUNTS/(c+'.npz'))
    k=np.array([data['x'][ix].sum(0)for ix in where]);n=np.array([data['tot'][ix].sum()for ix in where])
    return dict(coord=bins,x=k,tot=n,nm=data['nm'],spots=np.array(list(map(len,where))),res=(bins[:,0]+2*bins[:,1])%5==0)
def bm(b):return mark(b['x']*1e4/b['tot'][:,None],b['nm'].tolist(),miss=True)
def save_geo(c,bars,nm,x,tot,ng,files):
    assert len(bars)==len(set(bars))==len(tot)==len(x)
    good=(tot>=500)&(ng>=200)
    z=geo(*files,bars,good,c)
    k0=grid(z)[0];full=grid(z,'full')[0];tri=grid(z,'tri')[0]
    stats=[len(bars),sum(good),len(k0),sum((k0[:,0]+2*k0[:,1])%5==0),z['rad']*2,int(z['full'].sum()),int(z['tri'].sum()),len(full),len(tri)]
    if c!='OV511':
        ref=refgeom[lookup[c]]
        assert stats==[int(ref[h])for h in ['组织点','过深度点','过深度块','预留块','窗口宽','完整窗','错位窗','图像块','三窗共同块']],(c,stats)
    else:assert stats==[13128,4046,188,39,46,13128,11768,188,164]
    arrays(GEO/(c+'.npz'),**z)
    arrays(COUNTS/(c+'.npz'),nm=nm,x=x,tot=tot)
    print(c,stats,flush=True)
    return [c,lookup[c],qcm[c],*stats,len(nm),z['sha']]
