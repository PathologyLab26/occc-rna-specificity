"""图像线性读出。组块、标准化和模型函数不访问表达目标。"""
from spatial6 import *
def features(c,kind='full',shift=0):
    q=load(GEO/(c+'.npz'));img=load(IMG/(c+'.npz'))
    assert kind in ('full','tri')and shift in (-1,0,1)
    assert not shift or kind=='tri'
    p=np.full(len(q['xy']),-1,int);p[img['idx']]=np.arange(len(img['idx']))
    coord,ls=grid(q,kind);out=[]
    for u in ls:
        idx=u if shift==0 else q['left' if shift<0 else 'right'][u]
        assert (idx>=0).all()and(p[idx]>=0).all()
        if shift:
            diff=q['rc'][idx]-q['rc'][u];assert np.all(diff==np.array([0,10*shift]))
        xy=q['xy'][u]/q['wh'];x,y=xy.T
        pos=np.stack([x,y,x*x,y*y,x*y],axis=1)
        out.append(np.concatenate([img['rgb'][p[idx]].mean(0),pos.mean(0),img['deep'][p[idx]].mean(0,dtype=np.float64)]))
    X=np.array(out)
    assert X.shape==(len(coord),523)and np.isfinite(X).all()
    return coord,X
def fit_images(cohort,F,Y,aug):
    x=np.concatenate([F[k]for k in cohort])
    y=np.concatenate([Y[k]for k in cohort])
    # 每人总权重相同，块等权
    w=np.concatenate([np.full(len(Y[c]),1/len(Y[c])/len(cohort))for c in cohort])
    assert abs(w.sum()-1)<1e-12 and np.isfinite(y).all()
    m=w@x;std=np.sqrt(w@((x-m)**2));intercept=w@y
    keep=(np.ptp(x,axis=0)>0)&(std>np.finfo(float).eps*np.maximum(1.,np.abs(m))*16)
    if not aug:keep[11:]=False
    ids=np.flatnonzero(keep);scale=std[ids].copy()
    for cond in [ids<11,ids>=11]:
        if cond.any():scale[cond]*=np.sqrt(cond.sum())
    z=(x[:,ids]-m[ids])/scale
    H=np.eye(z.shape[1])+z.T@(z*w[:,None])
    v=z.T@(w*(y-intercept));coef=np.linalg.solve(H,v)
    assert np.max(abs(H@coef-v))<1e-11
    # 独立对偶核验
    zw=z*np.sqrt(w[:,None]);u=np.linalg.solve(np.eye(len(w))+zw@zw.T,np.sqrt(w)*(y-intercept))
    assert max(abs(zw.T@u-coef))<1e-10
    return dict(ids=ids,m=m[ids],scale=scale,coef=coef,intercept=intercept,train=np.asarray(cohort))
def inference(p,x):
    return p['intercept']+((x[:,p['ids']]-p['m'])/p['scale'])@p['coef']
def correlation(x,y):return rho(x,y)if len(x)>=10 else np.nan
def make_predictions(c,mod):
    pred={}
    for kind,k,pre in [('full',0,'F'),('tri',0,'T'),('tri',-1,'L'),('tri',1,'R')]:
        coord,x=features(c,kind,k)
        if k:assert np.array_equal(coord,pred['Tcoord'])
        pred[pre+'coord']=coord
        pred[pre]=np.stack([inference(model,x)for model in mod])
    return pred
def scores(pred,c):
    z=block(c,'full');t=block(c,'tri')
    assert np.array_equal(pred['Fcoord'],z['coord'])and np.array_equal(pred['Tcoord'],t['coord'])
    yf=bm(z)[:,0];yt=bm(t)[:,0]
    out={k:np.array([correlation(r,yf if k=='F'else yt)for r in pred[k]])for k in ['F','T','L','R']}
    r0,r1=out['F'];c0,c1=out['T'];l0,l1=out['L'];d0,d1=out['R']
    return [c,qcm[c],len(yf),len(yt),r0,r1,r1-r0,c0,c1,c1-c0,l1,d1,c1-(l1+d1)/2,l0,d0,c0-(l0+d0)/2]
HROW=['标本','人审','完整块','三窗块','基础','增强','增强减基础','三窗基础','三窗增强','三窗增强减基础','左移增强','右移增强','对齐减错移','左移基础','右移基础','基础对齐减错移']
def aggregate(table,group):
    v=[r for r in table if all(np.isfinite(r[i]) for i in [4,5,6,7,8,10,11,12])]
    rows=[]
    for drop in ['全',*[r[0]for r in v]]:
        a=np.array([[r[5],r[6],r[12],r[4],r[8],r[9]]for r in v if r[0]!=drop],float).reshape(-1,6)
        med=np.median(a,0)if len(a)else np.full(6,np.nan)
        rows.append([group,drop,len(a),*med,*np.sum(a[:,:3]>0,0),int(all(med[:3]>0))])
    return rows,bool(len(v)>=6 and all(r[-1]for r in rows))
HSUM=['范围','删除','合格人数','增强相关中位','增强减基础中位','对齐减错移中位','基础相关中位','三窗增强中位','三窗增强减基础中位','增强正数','增益正数','错移差正数','三个均正']
