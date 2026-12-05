"""CytosolQuant author-processed MATLAB matrices; not a raw-image processor."""
import warnings
import numpy as np
import pandas as pd
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from .common import child, write_json
from .dose_math import response, fit_response, absolute_ic50


def mat(path):
    return loadmat(path, simplify_cells=True)


def run(cfg, root, output):
    out = output/'results'
    out.mkdir()
    seqs = cfg['sequences']
    if not 1 <= len(seqs) <= 2:
        raise ValueError('The figure adapter supports one or two sequences')
    norm = cfg['normalization']
    t0 = norm['release_frame_zero_based']
    frame_minutes = cfg['frame_interval_minutes']
    endpoint = cfg['endpoint_hours']
    offset = endpoint*60/frame_minutes
    if not np.isclose(offset,round(offset)):
        raise ValueError('Endpoint must fall on an acquired frame')
    tend = t0+int(round(offset))
    thresholds = cfg['quality_thresholds']
    primary = thresholds[0]
    rng = np.random.default_rng(cfg['seed'])
    plt.rcParams.update({'font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42})
    def export(fig,name):
        for ext in ['png','svg','pdf']:
            fig.savefig(out/f'{name}.{ext}',dpi=320,facecolor='white',bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
    ctrl = mat(child(root,cfg['control_file']))['collectedData']['timeShift']['maskedData']['bcTraces']['eGFP']
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        correction = pd.Series(np.nanmean(ctrl,axis=1)).rolling(norm['rolling_window'],center=True,min_periods=1).mean().to_numpy()
    correction /= correction[t0]
    correction[:norm['hold_before']] = correction[norm['hold_before']-1]
    correction[norm['hold_from']:] = correction[norm['hold_from']]
    if not np.all(np.isfinite(correction) & (correction>0)):
        raise ValueError('Invalid control normalization')
    pd.DataFrame({'frame_zero_based':np.arange(len(correction)),'control_correction':correction}).to_csv(out/'normalization_control.csv',index=False)
    datasets={};audit={};fits={};cv={};metric_rows=[];pred_rows=[];traces=[];curves=[]
    for seq in seqs:
        name=seq['name']
        c=mat(child(root,seq['trace_file']))['collectedData']['timeShift']
        m=mat(child(root,seq['fit_file']))
        raw=c['maskedData']['bcTraces']['eGFP'].astype(float);ids=np.asarray(c['ID'])
        if raw.shape[0]!=len(correction) or tend>=raw.shape[0] or raw.shape[1]!=ids.shape[0] or ids.shape[0]!=m['BIC'].shape[0]:
            raise ValueError('Matrix dimensions or endpoint do not agree')
        rows=np.arange(raw.shape[1]);idx=np.argmin(m['BIC'],axis=1)
        dose=m['fitted_siRNA'][rows,idx];quality=m['R2_full'][rows,idx]
        start,stop=norm['missed_event_window']
        missed=np.min(np.where(np.isnan(raw[start:stop]),np.inf,raw[start:stop]),axis=0)<norm['missed_event_floor']
        base=np.isfinite(raw[t0]) & ~missed & np.isfinite(dose) & (dose>0)
        corrected=raw/correction[:,None]
        with np.errstate(divide='ignore',invalid='ignore'):
            y=corrected/corrected[t0]
        keep=base & (quality>primary);order=np.flatnonzero(keep)[np.argsort(dose[keep])]
        if not len(order):raise ValueError('No traces pass the primary filter')
        if seq.get('compact_file'):
            compact=mat(child(root,seq['compact_file']))
            if not (np.allclose(dose[order],compact['siRNA_traces'],rtol=1e-8,atol=1e-8) and np.allclose(y[:,order],compact['eGFP_traces'],equal_nan=True,rtol=1e-8,atol=1e-8)):
                raise ValueError('Normalization or cell mapping disagrees with author compact arrays')
        md=pd.DataFrame({'sequence':name,'matrix_column_zero_based':rows,'experiment':ids[:,1],'position':ids[:,2],'cell':ids[:,3],'dose_nM':dose,'release_fit_R2':quality,'base_eligible':base,'endpoint_response':y[tend]})
        md.to_csv(out/f'{name}_cell_metadata.csv',index=False)
        datasets[name]={'raw':raw,'ids':ids,'dose':dose,'quality':quality,'base':base,'corrected':corrected,'y':y,'color':seq['color']}
        audit[name]={}
        cv[name]={}
        for q in thresholds:
            k=base & (quality>q);valid=k & np.isfinite(y[tend]);xx=dose[valid];yy=y[tend,valid];groups=ids[valid,1]
            audit[name][str(q)]={'n_traces':int(k.sum()),'n_at_endpoint':int(valid.sum()),'n_experiments':len(np.unique(ids[k,1])),'n_experiments_at_endpoint':len(np.unique(groups))}
            records=[];excluded=[]
            for group in np.unique(groups):
                test=groups==group;train=~test
                if test.sum()<cfg['cv']['min_test_cells'] or train.sum()<cfg['cv']['min_train_cells'] or len(np.unique(groups[train]))<cfg['cv']['min_train_experiments']:
                    excluded.append({'experiment':str(group),'reason':'insufficient test cells or training observations/groups'});continue
                p=fit_response(xx[train],yy[train]);pred=response(p,xx[test]);baseline=float(np.mean(yy[train]))
                model_mae=float(np.mean(np.abs(yy[test]-pred)));base_mae=float(np.mean(np.abs(yy[test]-baseline)))
                row={'sequence':name,'quality_threshold':q,'experiment':str(group),'n_test_cells':int(test.sum()),'dose_model_MAE':model_mae,'training_mean_MAE':base_mae,'improvement_MAE':base_mae-model_mae}
                records.append(row);metric_rows.append(row)
                for obs,guess,d in zip(yy[test],pred,xx[test]):pred_rows.append({'sequence':name,'quality_threshold':q,'experiment':str(group),'dose_nM':d,'observed':obs,'predicted':guess,'baseline_prediction':baseline})
            if not records:raise ValueError('No eligible held-out experiments')
            values=np.array([r['improvement_MAE'] for r in records]);boot=rng.choice(values,(cfg['cv']['bootstrap_resamples'],len(values)),replace=True).mean(axis=1)
            cv[name][str(q)]={'n_experiments':len(records),'macro_MAE_model':float(np.mean([r['dose_model_MAE'] for r in records])),'macro_MAE_baseline':float(np.mean([r['training_mean_MAE'] for r in records])),'mean_MAE_improvement':float(values.mean()),'improvement_CI95_bootstrap_experiments':np.quantile(boot,[.025,.975]).tolist(),'excluded_folds':excluded}
    fig,axs=plt.subplots(2,len(seqs),figsize=(7.2,5.6),squeeze=False)
    fig.subplots_adjust(left=.10,right=.98,bottom=.12,top=.85,hspace=.65,wspace=.36)
    fig.suptitle('Reproduction | Cytosolic dose and functional knockdown')
    fig.text(.5,.91,f"{cfg['source']['anchor_figure']}; primary release-fit R2 > {primary}",ha='center',fontsize=7)
    quintile_colors=plt.cm.Blues(np.linspace(.9,.25,cfg['dose_bins']))
    for j,seq in enumerate(seqs):
        name=seq['name'];d=datasets[name];keep=d['base'] & (d['quality']>primary);order=np.flatnonzero(keep)[np.argsort(d['dose'][keep])]
        edges=np.rint(np.arange(cfg['dose_bins']+1)*len(order)/cfg['dose_bins']).astype(int);frames=np.arange(max(0,t0-cfg['pre_release_frames']),tend+1);hours=(frames-t0)*frame_minutes/60
        ax=axs[0,j]
        for k in range(cfg['dose_bins']):
            cols=order[edges[k]:edges[k+1]]
            if len(cols)<2:raise ValueError('Too few cells for configured dose bins')
            tr=d['corrected'][frames][:,cols]/np.mean(d['corrected'][t0,cols]);n=np.sum(np.isfinite(tr),axis=1)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning);mu=np.nanmean(tr,axis=1);sd=np.nanstd(tr,axis=1,ddof=1)
            ci=1.28*sd/np.sqrt(np.maximum(n,1));mu[n<5]=np.nan;ci[n<5]=np.nan
            ax.plot(hours,mu,c=quintile_colors[k],lw=1.1,label=f"Q{k+1}: {np.median(d['dose'][cols]):.2g} nM");ax.fill_between(hours,mu-ci,mu+ci,color=quintile_colors[k],alpha=.18,lw=0)
            traces.extend({'sequence':name,'quantile':k+1,'hours':t,'mean':u,'CI80_lower':lo,'CI80_upper':hi,'n_observed':int(nn)} for t,u,lo,hi,nn in zip(hours,mu,mu-ci,mu+ci,n))
        ax.set(xlabel='Time after cytosolic release (h)',ylabel='Relative target expression',title=f'{name}: {len(order)} traces');ax.legend(ncol=2,fontsize=5.8)
        ax=axs[1,j];ten=keep & np.isfinite(d['y'][tend]);xx=d['dose'][ten];yy=d['y'][tend,ten];p=fit_response(xx,yy);grid=np.geomspace(xx.min()*.8,xx.max()*1.2,300)
        fits[name]={'bottom':float(p[0]),'relative_ec50_nM':float(np.exp(p[1])),'Hill_slope':float(p[2]),'absolute_IC50_nM':absolute_ic50(p),'n_cells':len(xx)}
        ax.scatter(xx,yy,s=9,c=seq['color'],alpha=.45,edgecolors='none');ax.plot(grid,response(p,grid),c='#263646');ax.axhline(.5,c='gray',ls=':',lw=.6)
        ax.set(xscale='log',xlabel='Estimated cytosolic siRNA (nM)',ylabel=f'Relative target at {endpoint:g} h',title=f'{name}: {len(xx)} endpoint observations')
        curves.extend({'sequence':name,'dose_nM':x,'prediction':v} for x,v in zip(grid,response(p,grid)))
    export(fig,'figure_1_reproduction')
    metrics=pd.DataFrame(metric_rows);preds=pd.DataFrame(pred_rows)
    metrics.to_csv(out/'held_out_experiment_metrics.csv',index=False);preds.to_csv(out/'held_out_predictions.csv',index=False)
    pd.DataFrame(traces).to_csv(out/'figure_1_timecourse_source.csv',index=False);pd.DataFrame(curves).to_csv(out/'figure_1_dose_curve_source.csv',index=False)
    fig=plt.figure(figsize=(7.2,6.0));gs=fig.add_gridspec(3,len(seqs),height_ratios=[1,1,.85],left=.11,right=.98,bottom=.12,top=.86,hspace=.70,wspace=.38)
    fig.suptitle('Exploration | Prediction in held-out experiments')
    for j,seq in enumerate(seqs):
        name=seq['name'];p=preds[(preds.sequence==name)&np.isclose(preds.quality_threshold,primary)];m=metrics[(metrics.sequence==name)&np.isclose(metrics.quality_threshold,primary)]
        ax=fig.add_subplot(gs[0,j]);ax.scatter(p.observed,p.predicted,s=9,c=seq['color'],alpha=.45);mx=max(1.2,p.observed.max()+.05);ax.plot([0,mx],[0,mx],c='gray',ls='--',lw=.7);ax.set(xlabel='Observed response',ylabel='Held-out prediction',title=name)
        ax=fig.add_subplot(gs[1,j])
        for row in m.itertuples():ax.plot([0,1],[row.training_mean_MAE,row.dose_model_MAE],'-o',c=seq['color'],alpha=.5,lw=.7,ms=3)
        ax.set(xticks=[0,1],xticklabels=['Training mean','Dose model'],ylabel='Experiment MAE')
    ax=fig.add_subplot(gs[2,:]);box=ax.get_position();ax.set_position([.28,box.y0,.69,box.height]);labels=[];pos=0
    for seq in seqs:
        for q in thresholds:
            stat=cv[seq['name']][str(q)];mu=stat['mean_MAE_improvement'];lo,hi=stat['improvement_CI95_bootstrap_experiments'];ax.errorbar(mu,pos,xerr=[[max(0,mu-lo)],[max(0,hi-mu)]],fmt='o',c=seq['color'],capsize=2,ms=4);labels.append(f"{seq['name']}, R2 > {q}");pos+=1
    ax.axvline(0,c='gray',ls='--',lw=.7);ax.set(yticks=range(pos),yticklabels=labels,xlabel='Baseline MAE - dose model MAE');ax.invert_yaxis()
    fig.canvas.draw()
    if any(label.get_window_extent(fig.canvas.get_renderer()).x0<0 for label in ax.get_yticklabels()):raise ValueError('Figure labels need a wider left margin')
    export(fig,'figure_2_exploration')
    write_json(out/'data_audit.json',{'source':cfg['source'],'sequences':audit,'normalization':'Fixed inactive-siRNA control correction; compact-array agreement checked when supplied'})
    write_json(out/'dose_response_fits.json',fits);write_json(out/'validation_results.json',cv)
    (out/'figure_legends.txt').write_text(f"Figure 1: processed-data reconstruction of {cfg['source']['anchor_figure']}, DOI {cfg['source']['doi']}. Time zero and normalization follow the configured author-processed matrix adapter. Dose quantiles use group baseline normalization. Shading is a descriptive cell-level 80% interval. Endpoint fits use a top-fixed-one logistic model with nonnegative bottom, unlike original shared-across-time fitting.\n\nFigure 2: exploratory leave-one-experiment-out prediction, fitted separately by sequence. Training-only mean baseline. Equal-experiment MAE; descriptive bootstrap intervals with {cfg['cv']['bootstrap_resamples']} resamples, seed {cfg['seed']}. High-quality sensitivity is retained even when improvement intervals include zero.\n",encoding='utf-8')
