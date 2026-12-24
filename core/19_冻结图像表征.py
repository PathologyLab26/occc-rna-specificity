"""仅用图像、位置和质控掩码提特征。图像打分分开执行。按用户本机容量，CPU 运行。"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spatial6 import *
import pickletools,time
os.environ['OMP_NUM_THREADS']='8';os.environ['MKL_NUM_THREADS']='8'
import torch,torchvision
torch.set_num_threads(8);torch.set_num_interop_threads(1);torch.manual_seed(20261222)
check(ST/'02_几何指纹.json')
def network():
    p=source(12,'.pth')
    assert digest(p)=='f37072fd47e89c5e827621c5baffa7500819f7896bbacec160b1a16c560e07ec'
    model=torchvision.models.resnet18(weights=None)
    # 只解释本次固定归档的名称和连续 float32 段。绝不运行文件中的对象和指令。
    target=model.state_dict();keys=[k for k in target if not k.endswith('.num_batches_tracked')]
    with zipfile.ZipFile(p)as z:
        assert z.testzip()is None
        ops=list(pickletools.genops(z.read('archive/data.pkl')))
        labels=[v for op,v,_ in ops if op.name=='BINUNICODE' and v not in ('cpu','storage')]
        assert len(labels)==len(set(labels))==204 and len(keys)==102 and set(labels[::2])==set(keys)
        assert sum(op.name=='BINPERSID'for op,v,_ in ops)==102
        assert {v for op,v,_ in ops if op.name=='GLOBAL'}=={'torch FloatStorage','torch._utils _rebuild_tensor_v2','torch._utils _rebuild_parameter','collections OrderedDict'}
        for n,sid in zip(labels[::2],labels[1::2]):
            assert sid.isdigit()and target[n].dtype==torch.float32
            v=z.read('archive/data/'+sid)
            assert len(v)==4*target[n].numel()
            a=np.frombuffer(v,dtype='<f4').copy().reshape(tuple(target[n].shape))
            assert np.isfinite(a).all()
            if n.endswith('running_var'):assert np.all(a>=0)
            target[n]=torch.from_numpy(a)
    model.load_state_dict(target,strict=True)
    model.fc=torch.nn.Identity();model.requires_grad_(False)
    return model.eval().to(memory_format=torch.channels_last)
net=network()
def forward(a):
    u=torch.from_numpy(a).permute(0,3,1,2).float().div_(255.)
    u.sub_(torch.tensor([.485,.456,.406])[None,:,None,None]).div_(torch.tensor([.229,.224,.225])[None,:,None,None])
    with torch.inference_mode():y=net(u).numpy()
    assert y.shape==(len(a),512)and (y>=0).all()and np.isfinite(y).all()
    return y
def run(c):
    p=IMG/(c+'.npz');g=load(GEO/(c+'.npz'))
    if p.exists():
        old=load(p);assert old['fingerprint'].item()==digest(Path(__file__)) and old['idx'].size==int(g['full'].sum())
        print('已验证现有',c,flush=True);return
    t0=time.time();u=get_image(c)
    sel=np.flatnonzero(g['full']);pix=np.rint(g['xy']).astype(int);rad=g['rad'].item()
    f0=np.empty((len(sel),6));f1=np.empty((len(sel),512),np.float32)
    start=0
    for pos in range(0,len(sel),48):
        k=sel[pos:pos+48];raw=np.empty((len(k),2*rad,2*rad,3),np.uint8);tail=np.empty((len(k),224,224,3),np.uint8)
        for ii,o in enumerate(k):
            x,y=pix[o];tile=u.crop((x-rad,y-rad,x+rad,y+rad))
            raw[ii]=np.asarray(tile);tail[ii]=np.asarray(tile.resize((224,224),resample=Image.Resampling.BILINEAR))
        f0[pos:pos+len(k)]=np.column_stack([np.mean(raw,axis=(1,2)),np.std(raw,axis=(1,2))])/255.
        f1[pos:pos+len(k)]=forward(tail)
        if pos==0:
            y1=forward(tail[:2])
            assert np.max(abs(y1-f1[:2]))<3e-4
        if pos%960==0:print(c,pos+len(k),'/',len(sel),'秒',round(time.time()-t0,1),flush=True)
    assert np.all(np.isfinite(f0))and np.std(f1)>0
    arrays(p,idx=sel,rgb=f0,deep=f1,fingerprint=digest(Path(__file__)))
    print('完成',c,len(sel),round(time.time()-t0,2),now(),flush=True)
print(torch.__version__,torchvision.__version__,torch.get_num_threads(),now(),flush=True)
oc='--oc' in sys.argv
if oc:
    check(CHK/'05_外测锁定.json')
    if not js(CHK/'04_门槛.json')['通过']:raise SystemExit('外测未达到预先条件，不进行图像解释。')
cohort=OC if oc else AU+JP
for c in cohort:run(c)
seal(IMG/('01_OCCC特征.json'if oc else '00_开发和外测特征.json'),[J/'19_冻结图像表征.py',ST/'02_几何指纹.json',*[IMG/(s+'.npz')for s in cohort]],'冻结ResNet18全局池化512维。未访问测量目标。'+torch.__version__+' '+torchvision.__version__)
