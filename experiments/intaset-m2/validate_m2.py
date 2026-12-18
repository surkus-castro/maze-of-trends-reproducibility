"""Chronological, held-out channel verification for InTaSet-ID-4T-M2."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

LAGS = np.array([0, 5, 10, 20, 30, 50, 80, 100])
HORIZONS = (50, 100)
TARGETS = ('Tank 1', 'Tank 3', 'Tank 4')
MODELS = {'Target and pumps': (1, 5, 6), 'Target, Tank 2 and pumps': (1, 2, 5, 6)}
ALPHAS = (0.1, 1, 10, 100)
SEED = 195922

def read_run(root, split):
    (p,) = root.rglob(f'InTaSet-ID-4T-M2_{split}.xlsx')
    with p.open('rb') as f:
        book=load_workbook(f,read_only=True,data_only=True)
        sheet = book.active
        header=tuple(str(v).replace(' - ','').strip() for v in next(sheet.values))
        assert header == ('Time','Tank 1','Tank 2','Tank 3','Tank 4','Pump 1','Pump 2')
        values = np.asarray(list(sheet.values)[1:],dtype=float)
        book.close()
    assert values.shape == ((21000 if split=='Training' else 3000),7)
    assert np.all(np.isfinite(values)) and np.allclose(np.diff(values[:,0]),.1,atol=1e-8)
    return values

def features(run, indices, channels):
    return run[indices[:,None,None] - LAGS[None,:,None], channels].reshape(len(indices),-1)

def targets(run, indices, horizon):
    future = run[indices+horizon][:, [1,3,4]].copy()
    future[:,0] -= run[indices,1]
    return future

def ridge(x,y,alpha):
    mean=x.mean(axis=0); scale=x.std(axis=0)
    scale[scale==0]=1
    z=(x-mean)/scale
    y0=y.mean(axis=0)
    beta=np.linalg.solve(z.T@z+alpha*np.eye(z.shape[1]), z.T@(y-y0))
    return lambda xx: (xx-mean)/scale@beta+y0

def split_origins(first, stop, horizon):
    return np.arange(first,stop-horizon,10)

def accuracy(p,lo,hi,y,prob,levels):
    errors=p-y
    event=y[:,0]>0
    covered=(lo<=y)&(y<=hi)
    return {
       'mae':dict(zip(TARGETS,np.abs(errors).mean(axis=0))),
       'rmse':dict(zip(TARGETS,np.sqrt((errors**2).mean(axis=0)))),
       'empirical_90_coverage':dict(zip(TARGETS,covered.mean(axis=0))),
       'median_90_width':dict(zip(TARGETS,np.median(hi-lo,axis=0))),
       'mean_forecast_probability':float(prob.mean()),
       'event_frequency':float(event.mean()),
       'brier':float(np.mean((prob-event)**2)),
       'log_loss':float(-np.mean(np.where(event,np.log(prob),np.log1p(-prob)))),
       'calibration_event_frequency':float(levels),
    }

def bootstrap(differences,rng):
    n=len(differences); result={}
    for length in (10,20,40):
        k=int(np.ceil(n/length))
        starts=rng.integers(0,n-length+1,size=(3000,k))
        sample=(starts[:,:,None]+np.arange(length)).reshape(3000,-1)[:,:n]
        stat=differences[sample].mean(axis=1)
        result[str(length)]=np.quantile(stat,[.025,.975],axis=0).T.tolist()
    return result

def run(root, output):
    train=read_run(root,'Training'); test=read_run(root,'Testing')
    # Verify that the pre-split test channels cannot enter a model design matrix.
    assert all(3 not in c and 4 not in c for c in MODELS.values())
    output.mkdir(parents=True,exist_ok=True)
    result={'provenance':{'dataset_doi':'10.5281/zenodo.17652851','train_rows':len(train),
                          'test_rows':len(test),'step_sec':.1,'issue_stride_sec':1,
                          'lag_seconds':(LAGS/10).tolist(),
                          'fit_origin_max_segment_end_sec':1400,
                          'tune_segment_end_sec':1750,'calibration_segment_end_sec':2100,
                          'selection':'minimum mean standardized validation MSE',
                          'event':'Tank 1 level increases over the stated horizon',
                          'bootstrap':'paired moving blocks; 3000 draws per length; exploratory'},
            'horizons':{}}
    issue_rows=[]
    for h in HORIZONS:
        fit=split_origins(LAGS[-1],14000,h)
        tune=split_origins(14000,17500,h)
        cal=split_origins(17500,len(train),h)
        refit=split_origins(LAGS[-1],17500,h)
        hold=split_origins(LAGS[-1],len(test),h)
        yf,yt,yc,yr,yh=(targets(a,i,h) for a,i in
                         [(train,fit),(train,tune),(train,cal),(train,refit),(test,hold)])
        assert fit[-1]+h<tune[0] and refit[-1]+h<cal[0]
        station=float((yc[:,0]>0).mean())
        prevalence=float((yh[:,0]>0).mean())
        report={'n_test':len(hold),'n_calibration':len(cal),
                'test_event_frequency':prevalence,'reference_probability':station,
                'reference_brier':float(np.mean((station-(yh[:,0]>0))**2)),
                'persistence_tank1_rmse':float(np.sqrt(np.mean(yh[:,0]**2))),
                'models':{}}
        losses=[]
        for name,cols in MODELS.items():
            xf,xt,xc,xr,xh=(features(a,i,cols) for a,i in
                            [(train,fit),(train,tune),(train,cal),(train,refit),(test,hold)])
            standard=np.maximum(yf.std(axis=0),1e-8)
            scores=[np.mean(((ridge(xf,yf,alpha)(xt)-yt)/standard)**2) for alpha in ALPHAS]
            selected=ALPHAS[int(np.argmin(scores))]
            model=ridge(xr,yr,selected)
            ph=model(xh)
            errors=yc-model(xc)
            qlo,qhi=np.quantile(errors,[.05,.95],axis=0)
            lo,hi=ph+qlo,ph+qhi
            exceed=(errors[:,0,None]>-ph[:,0]).sum(axis=0)
            prob=(exceed+.5)/(len(errors)+1)
            report['models'][name]={'selected_alpha':selected,
                'test':accuracy(ph,lo,hi,yh,prob,station)}
            tail=hold>=300
            report['models'][name]['test_after_30s']=accuracy(ph[tail],lo[tail],hi[tail],yh[tail],prob[tail],station)
            losses.append(np.column_stack(((prob-(yh[:,0]>0))**2,np.abs(ph-yh))))
            for i,idx in enumerate(hold):
                issue_rows.append(dict(horizon_s=h/10,model=name,origin_s=test[idx,0],
                    valid_s=test[idx+h,0],probability_tank1_rises=prob[i],
                    realized_tank1_rises=int(yh[i,0]>0),
                    tank1_level_observed=test[idx+h,1],tank1_level_predicted=test[idx,1]+ph[i,0],
                    tank1_lower=test[idx,1]+lo[i,0],tank1_upper=test[idx,1]+hi[i,0],
                    tank3_observed=yh[i,1],tank3_predicted=ph[i,1],tank3_lower=lo[i,1],tank3_upper=hi[i,1],
                    tank4_observed=yh[i,2],tank4_predicted=ph[i,2],tank4_lower=lo[i,2],tank4_upper=hi[i,2]))
        diff=losses[1]-losses[0]
        report['paired_differences']={'order':['Brier','Tank 1 absolute error','Tank 3 absolute error','Tank 4 absolute error'],
            'augmented_minus_target_only':diff.mean(axis=0).tolist(),
            'bootstrap_intervals_95_by_block_seconds':bootstrap(diff,np.random.default_rng(SEED+h))}
        result['horizons'][str(h//10)]=report
    (output/'MoT_InTaSet_M2_Metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    with (output/'MoT_InTaSet_M2_Forecasts.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(issue_rows[0]))
        w.writeheader();w.writerows(issue_rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset-root',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args()
    run(a.dataset_root,a.output_dir)
