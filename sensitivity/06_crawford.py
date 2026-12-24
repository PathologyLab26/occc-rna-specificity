"""Adapt the published mpmp training function. See MPMP/NOTICE.txt."""
from pathlib import Path
import sys,os,csv,io
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from occc_inputs import *

import tempfile,hashlib,importlib.util
from sklearn.pipeline import Pipeline
from sklearn.linear_model import SGDClassifier
from sklearn.model_selection import cross_val_predict,GridSearchCV,GroupKFold
from sklearn.metrics import roc_auc_score
from types import SimpleNamespace
import sklearn
def gettrainer(file):
    # Use the reviewed training function only, with two compatibility changes.
    assert hashlib.sha256(file.read_bytes()).hexdigest()=='0b63b3b875ec53c157ae17fc550878f2c154d0f494cdc4350ce4a6acf5348738'
    raw=file.read_text('utf8')
    s=raw[raw.index('def train_linear_classifier('):raw.index('def train_linear_params(')]
    assert s.count("loss='log'")==1 and s.count('n_jobs=-1')==2
    s=s.replace("loss='log'","loss='log_loss'").replace('n_jobs=-1','n_jobs=1')
    env={k:globals()[k] for k in ('Pipeline','SGDClassifier','GridSearchCV','cross_val_predict')}
    exec(compile(s,'mpmp training function','exec'),env)
    return env['train_linear_classifier']
def rank(v):return np.sign(v[:,:,None]-v[:,None,:]).sum(2)/117.
def main(src):
    clf=gettrainer(src)
    trans=rank(x);evp=rank(z);R=ext['rec']
    rec=rank(raw['r29'][R][:,m]);h=ext['gre'][R]
    folds=list(GroupKFold(n_splits=3).split(trans,groups=st))
    for a,b0 in folds:
        assert not (set(st[a])&set(st[b0]))
        assert ((y[b0].min(0)==0)&(y[b0].max(0)==1)).all()
    print('Versions and held-out counts',sklearn.__version__,[len(q[1]) for q in folds])
    ww=[];scores=[]
    for t,tar in enumerate('AP'):
        fit,train,pred,ignore=clf(trans,evp,SimpleNamespace(status=y[:,t]),
            [1e-4,.001,.01,.1,1,10],[0,.05,.1,.3,.5,.7,.9,1],42,n_folds=folds)
        pars=fit.best_params_
        est=fit.best_estimator_.named_steps['classify']
        bet=est.coef_.ravel()
        assert np.max(abs(pred-(evp@bet+est.intercept_[0])))<1.e-10
        ww.append([tar,pars['classify__alpha'],pars['classify__l1_ratio'],fit.best_score_,np.sum(bet!=0),est.intercept_[0],*bet])
        print(ww[-1][:5])
        scores.extend([[tar,p['classify__alpha'],p['classify__l1_ratio'],*row] for p,row in zip(fit.cv_results_['params'],np.stack([fit.cv_results_['split'+str(j)+'_test_score']for j in range(3)]).T)])
    tab('06_mpmp_weights.csv','rule alpha l1ratio inner_AP nonzero intercept '+' '.join(nm),ww)
    tab('06_mpmp_grid.csv','rule alpha l1ratio fold1 fold2 fold3',scores)
    copies={'mpmp':np.array([r[5:]for r in ww])}
    coeff=c.read(out/'04_en_weights.csv')
    for k,label in enumerate(['min','1se']):
        copies[label]=np.array([[float(r[f])for f in ['intercept',*nm]]for r in coeff if int(float(r['selection']))==k])
    res=[];raws=[]
    for tag,a,groups,bb in [('primary',evp,g,Bc),('rec27',rec,h,np.ones((1,len(h))))]:
        base=U if tag=='primary'else ev.preds('r29')[0][0][:,R][:,:,R]
        ref=[ev.run(base,groups,t,bb)[0]for t in range(2)]
        for method,w in copies.items():
            scores=a@w[:,1:].T+w[:,0]
            matrix=c.vote(scores[:,None,:]-scores[None,:,:]).transpose(2,0,1)
            assert np.all(matrix==-matrix.transpose(0,2,1))
            for t,tar in enumerate('AP'):
                target=np.array([int(i[t])for i in groups])
                stat,parts=ev.run(matrix,groups,t,bb)
                auc=roc_auc_score(target,scores[:,t])
                assert abs(stat['T'][0]-auc)<1.e-12
                row=[tag,method,tar,auc,stat['S'][0],stat['D'][0],toW(matrix,groups).mean(),*parts[3][3:7]]
                print(tag,method,tar,np.round(row[3:],5))
                res.append(row)
                if tag=='primary':
                    for k in ['T','S','D']:raws.append([method,tar,k,*ev.ci(stat[k]),*ev.ci(stat[k]-ref[t][k])[:3]])
    tab('06_all_aucs.csv','series method rule AUC S D W Dpairs Dwins Dties Dlosses',res)
    tab('06_scalar_intervals.csv','method rule measure value low high valid change change_low change_high',raws)
if __name__=='__main__':
    src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'MPMP'/'classification.py.txt'
    main(src)
