"""Count-based comparisons with explicit sample assignments and sensitivity groups."""
import gzip
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from .common import child, config_file, write_json


def selected_samples(cfg):
    md = pd.read_csv(config_file(cfg,'samples'),dtype={'sample':str}).set_index('sample')
    required={'group','chemistry','dose_mgkg','animal_group_code','primary_model'}
    if cfg['input']['format']=='salmon_3prime':required.add('file')
    if not required.issubset(md.columns) or not md.index.is_unique:
        raise ValueError('Sample metadata require unique IDs and the documented columns')
    values=md.primary_model.astype(str).str.lower()
    if not values.isin(['true','false','1','0']).all():
        raise ValueError('primary_model must be true/false or 1/0')
    md['primary_model']=values.isin(['true','1'])
    if md[list(required)].isna().any().any():
        raise ValueError('Required sample metadata contain missing values')
    return md


def prepare(cfg, root, out):
    out.mkdir()
    md=selected_samples(cfg)
    inp=cfg['input'];target=cfg['target']['gene_id'];annotation=pd.DataFrame()
    if inp['format']=='salmon_3prime':
        txmap={};names={};biotypes={}
        with gzip.open(child(root,inp['annotation']),'rt') as stream:
            for line in stream:
                if line.startswith('#'):continue
                fields=line.rstrip('\n').split('\t')
                if len(fields)!=9 or fields[2] not in ['gene','transcript']:continue
                attrs=dict(re.findall(r'(\w+) "([^"]+)"',fields[8]));gene=attrs['gene_id']
                names[gene]=attrs.get('gene_name',gene);biotypes[gene]=attrs.get('gene_biotype','')
                if fields[2]=='transcript':txmap[attrs['transcript_id']]=gene
        vectors={};coverage=[]
        for sample,row in md.iterrows():
            tab=pd.read_csv(child(root,row['file']),sep='\t',usecols=['Name','NumReads'])
            if tab.Name.duplicated().any() or not np.isfinite(tab.NumReads).all() or (tab.NumReads<0).any():
                raise ValueError('Invalid transcript counts: '+sample)
            tx=tab.Name.str.split('.').str[0] if inp.get('strip_transcript_version',True) else tab.Name
            tab['gene']=tx.map(txmap);total=float(tab.NumReads.sum());mapped=float(tab.loc[tab.gene.notna(),'NumReads'].sum())
            if total<=0 or mapped/total<inp['minimum_mapping_fraction']:
                raise ValueError('Transcript-to-gene coverage below configured floor: '+sample)
            vectors[sample]=tab.dropna(subset=['gene']).groupby('gene').NumReads.sum()
            coverage.append({'sample':sample,'count_mapping_fraction':mapped/total,'unmapped_reads':total-mapped})
        raw=pd.DataFrame(vectors).fillna(0);counts=raw.round().astype('int64')
        annotation=pd.DataFrame({'gene':list(names),'symbol':list(names.values()),'biotype':[biotypes[g] for g in names]}).set_index('gene')
        pd.DataFrame(coverage).to_csv(out/'mapping_coverage.csv',index=False)
    elif inp['format']=='gene_counts':
        counts=pd.read_csv(child(root,inp['counts_file']),index_col=0)
        if not counts.index.is_unique or not counts.columns.is_unique:
            raise ValueError('Gene and sample IDs must be unique')
        counts=counts.loc[:,md.index]
        if not np.isfinite(counts.to_numpy()).all() or (counts.to_numpy()<0).any() or not np.equal(counts,np.round(counts)).all().all():
            raise ValueError('gene_counts must be nonnegative integer counts, not TPM/FPKM')
        counts=counts.astype('int64');raw=counts.copy()
        annotation=pd.DataFrame({'symbol':counts.index},index=counts.index)
    else:raise ValueError('input.format must be salmon_3prime or gene_counts')
    keep=(counts>=cfg['filter']['min_count']).sum(axis=1)>=cfg['filter']['min_samples']
    counts=counts.loc[keep]
    if target not in counts.index:raise ValueError('Target absent or removed by the expression filter')
    counts.to_csv(out/'gene_counts.csv');md.to_csv(out/'sample_metadata.csv');annotation.to_csv(out/'gene_annotation.csv')
    raw.loc[keep].to_csv(out/'estimated_gene_counts_before_rounding.csv')
    write_json(out/'preparation_audit.json',{'samples':len(md),'primary_samples':int(md.primary_model.sum()),'genes_before_filter':len(raw),'genes_retained':len(counts),'target_gene':target,'annotation':inp.get('annotation'),'count_method':'Sum transcript NumReads and round at gene level for 3-prime counts; gene_counts inputs remain integers'})
    return counts,md,annotation


def degmask(tab, lfc, fdr, raw_p):
    return (tab.log2FoldChange.abs()>lfc)&(tab.pvalue<raw_p)&(tab.padj<fdr)


def descriptive_normalize(counts):
    positive=(counts>0).all(axis=1)
    if not positive.any():raise ValueError('No universally positive genes for descriptive median-ratio normalization')
    geo=np.exp(np.log(counts.loc[positive]).mean(axis=1))
    factors=counts.loc[positive].div(geo,axis=0).median(axis=0)
    if not np.isfinite(factors).all() or (factors<=0).any():raise ValueError('Invalid descriptive size factors')
    return counts.div(factors,axis=1)


def run(cfg,root,output):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    counts,metadata,annotation=prepare(cfg,root,output/'prepared')
    out=output/'results';out.mkdir()
    target=cfg['target']['gene_id'];symbol=cfg['target']['symbol'];threshold=cfg['thresholds'];raw_p=threshold['raw_p']
    md=metadata.loc[metadata.primary_model].copy();frame=counts.loc[:,md.index].T;frame=frame.loc[:,frame.sum(axis=0)>0]
    if target not in frame.columns:raise ValueError('Target has no counts in the primary cohort')
    if (md.groupby('group').size()<2).any():raise ValueError('Each primary group requires at least two independent samples')
    print('Fitting count model:',frame.shape,md.groupby('group').size().to_dict(),flush=True)
    dds=DeseqDataSet(counts=frame,metadata=md,design=cfg['design'],n_cpus=cfg.get('n_cpus',1),refit_cooks=True,quiet=True)
    dds.deseq2()
    norm=pd.DataFrame(dds.layers['normed_counts'],index=md.index,columns=frame.columns).T
    norm.to_csv(out/'normalized_gene_counts_primary.csv')
    pd.DataFrame({'size_factor':np.asarray(dds.obs['size_factors'])},index=md.index).to_csv(out/'normalization_size_factors.csv')
    results={};summary=[]
    def contrast(numerator,denominator):
        ds=DeseqStats(dds,contrast=['group',numerator,denominator],alpha=threshold['fdr'],independent_filter=False,n_cpus=cfg.get('n_cpus',1),quiet=True);ds.summary();return ds.results_df.copy()
    for spec in cfg['contrasts']:
        tab=contrast(spec['numerator'],spec['denominator']);tab['symbol']=annotation.symbol.reindex(tab.index);tab.to_csv(out/f"DE_{spec['name']}.csv");results[spec['name']]=tab
        non=tab.drop(index=target);mask=degmask(non,threshold['abs_log2fc'],threshold['fdr'],raw_p)
        summary.append({'chemistry':spec['chemistry'],'dose_mgkg':spec['dose_mgkg'],'group':spec['numerator'],'contrast':spec['name'],'n_treated':int((md.group==spec['numerator']).sum()),'n_control':int((md.group==spec['denominator']).sum()),'target_log2FC':float(tab.loc[target,'log2FoldChange']),'target_padj':float(tab.loc[target,'padj']),'target_relative_expression_model_percent':float(100*2**tab.loc[target,'log2FoldChange']),'non_target_DEG':int(mask.sum()),'non_target_up':int((mask&(non.log2FoldChange>0)).sum()),'non_target_down':int((mask&(non.log2FoldChange<0)).sum())})
        print('Contrast',spec['name'],'non-target DEGs',int(mask.sum()),flush=True)
    comparison=cfg['comparison'];parent=results[comparison['parent_contrast']];modified=results[comparison['modified_contrast']]
    direct=contrast(comparison['modified_group'],comparison['parent_group']);direct.to_csv(out/'DE_modified_vs_parent.csv')
    sm=pd.DataFrame(summary);sm.to_csv(out/'contrast_summary.csv',index=False)
    control=norm.loc[target,md.index[md.group==comparison['reference_group']]].mean()
    ts=md.copy();ts['target_percent_of_control_mean']=100*norm.loc[target,md.index]/control;ts.to_csv(out/'target_expression_per_sample.csv')
    sens=[]
    for fdr in cfg['sensitivity']['fdr']:
        for lfc in cfg['sensitivity']['abs_log2fc']:
            p=int(degmask(parent.drop(index=target),lfc,fdr,raw_p).sum());m=int(degmask(modified.drop(index=target),lfc,fdr,raw_p).sum())
            sens.append({'FDR':fdr,'abs_log2FC_threshold':lfc,'parent_non_target_DEG':p,'modified_non_target_DEG':m,'log2_count_ratio_with_half_count':float(np.log2((m+.5)/(p+.5)))})
    pd.DataFrame(sens).to_csv(out/'threshold_sensitivity.csv',index=False)
    allnorm=descriptive_normalize(counts);reference=[];genes=frame.columns.drop(target)
    for ref in cfg['reference_groups']:
        rs=metadata.index[metadata.animal_group_code.isin(ref['codes'])]
        if not len(rs):raise ValueError('Empty descriptive reference group: '+ref['label'])
        baseline=allnorm.loc[:,rs].mean(axis=1)
        for treatment in cfg['treated_subgroups']:
            ss=metadata.index[metadata.animal_group_code.isin(treatment['codes'])]
            if not len(ss):raise ValueError('Empty descriptive treatment group: '+treatment['label'])
            effect=np.log2((allnorm.loc[:,ss].mean(axis=1)+.5)/(baseline+.5))
            reference.append({'reference':ref['label'],'treated_subgroup':treatment['label'],'n_treated':len(ss),'n_reference':len(rs),'target_log2FC':float(effect.loc[target]),'median_absolute_non_target_log2FC':float(effect.loc[genes].abs().median())})
    ref=pd.DataFrame(reference);ref.to_csv(out/'reference_subgroup_sensitivity.csv',index=False)
    plt.rcParams.update({'font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42})
    colors=cfg['colors'];rng=np.random.default_rng(cfg['seed'])
    def savefig(fig,name):
        for ext in ['png','svg','pdf']:fig.savefig(out/f'{name}.{ext}',dpi=320,facecolor='white',bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
    fig=plt.figure(figsize=(7.2,5.5));gs=fig.add_gridspec(2,2,left=.11,right=.98,bottom=.12,top=.85,height_ratios=[1,.7],wspace=.36,hspace=.65)
    fig.suptitle('Reproduction | Target and transcriptome response')
    fig.text(.5,.91,cfg['source']['anchor_figure'],ha='center',fontsize=7)
    for j,(label,tab) in enumerate([(comparison['parent_label'],parent),(comparison['modified_label'],modified)]):
        ax=fig.add_subplot(gs[0,j]);sig=degmask(tab,threshold['abs_log2fc'],threshold['fdr'],raw_p);cols=np.full(len(tab),'#C7CDD2',dtype=object);cols[np.asarray(sig&(tab.log2FoldChange<0))]='#527D9B';cols[np.asarray(sig&(tab.log2FoldChange>0))]='#BA805A'
        vals=-np.log10(np.maximum(tab.pvalue.to_numpy(),1e-300));ax.scatter(tab.log2FoldChange,vals,s=4,c=cols,alpha=.65,edgecolors='none',rasterized=True)
        tx=tab.loc[target,'log2FoldChange'];ty=-np.log10(max(tab.loc[target,'pvalue'],1e-300));ax.scatter([tx],[ty],s=25,c='black',marker='D');ax.annotate(symbol,(tx,ty),xytext=(5,5),textcoords='offset points',fontsize=6.5)
        ax.set(xlabel='log2 fold change vs reference',ylabel='-log10(raw P)',title=f'{label}: {int(degmask(tab.drop(index=target),threshold["abs_log2fc"],threshold["fdr"],raw_p).sum())} non-target DEGs')
    ax=fig.add_subplot(gs[1,:])
    for j,(label,group) in enumerate([(comparison['reference_label'],comparison['reference_group']),(comparison['parent_label'],comparison['parent_group']),(comparison['modified_label'],comparison['modified_group'])]):
        v=ts.loc[ts.group==group,'target_percent_of_control_mean'];ax.scatter(j+rng.uniform(-.075,.075,len(v)),v,s=20,c=colors[label]);ax.plot([j-.14,j+.14],[v.mean(),v.mean()],c='black',lw=1)
    ax.set(xticks=[0,1,2],xticklabels=[comparison['reference_label'],comparison['parent_label'],comparison['modified_label']],ylabel=f'{symbol} (% reference mean)')
    savefig(fig,'figure_1_reproduction')
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.0));fig.subplots_adjust(left=.13,right=.98,bottom=.17,top=.84,hspace=.7,wspace=.42)
    fig.suptitle('Exploration | Target effect and transcriptome perturbation')
    fig.text(.5,.91,'Separate endpoints; non-target changes include direct and indirect effects',ha='center',fontsize=7)
    for chem in sm.chemistry.unique():
        ss=sm[sm.chemistry==chem].sort_values('dose_mgkg');axs[0,0].plot(ss.dose_mgkg,ss.target_relative_expression_model_percent,'o-',c=colors[chem],label=chem);axs[0,1].plot(ss.dose_mgkg,ss.non_target_DEG,'o-',c=colors[chem])
    doses=sorted(sm.dose_mgkg.unique())
    for ax in axs[0]:ax.set_xscale('log');ax.set_xticks(doses,labels=[f'{d:g}' for d in doses]);ax.set_xlabel('Dose (mg/kg)')
    axs[0,0].set(ylabel=f'Modelled {symbol} (% reference)',title='Primary groups: target');axs[0,0].legend(fontsize=6);axs[0,1].set(ylabel='Non-target DEG count',title='Primary groups: perturbation')
    grid=pd.DataFrame(sens).pivot(index='FDR',columns='abs_log2FC_threshold',values='log2_count_ratio_with_half_count');lim=max(1,float(np.max(np.abs(grid.to_numpy()))));ax=axs[1,0];ax.imshow(grid,aspect='auto',cmap='RdBu_r',vmin=-lim,vmax=lim)
    for i,fdr in enumerate(grid.index):
        for j,lfc in enumerate(grid.columns):
            row=next(s for s in sens if s['FDR']==fdr and s['abs_log2FC_threshold']==lfc);ax.text(j,i,f"{row['parent_non_target_DEG']} -> {row['modified_non_target_DEG']}",ha='center',va='center',fontsize=6,color='white' if abs(grid.iloc[i,j])>lim*.5 else 'black')
    ax.set(xticks=range(len(grid.columns)),xticklabels=grid.columns,yticks=range(len(grid.index)),yticklabels=grid.index,xlabel='Absolute log2FC threshold',ylabel='BH FDR',title='Parent -> modified DEG count')
    ax=axs[1,1]
    for group in cfg['treated_subgroups']:
        ss=ref[ref.treated_subgroup==group['label']];ax.plot(range(len(ss)),ss.target_log2FC,'o-',label=group['label'])
    ax.axhline(0,c='gray',ls=':',lw=.7);ax.set(xticks=range(len(cfg['reference_groups'])),xticklabels=[r['label'] for r in cfg['reference_groups']],xlabel='Reference subgroup',ylabel=f'{symbol} log2FC (descriptive)',title='Retained subgroup heterogeneity');ax.legend(fontsize=5.5,loc='center right')
    fig.text(.13,.06,'Threshold panel: log2[(modified + 0.5)/(parent + 0.5)]. Group codes are sample labels.',fontsize=6)
    fig.text(.13,.03,'Reference sensitivity uses common descriptive normalization; group codes are not verified batch IDs.',fontsize=6)
    savefig(fig,'figure_2_exploration')
    result={'source':cfg['source'],'primary_group_sizes':md.groupby('group').size().to_dict(),'target_gene':target,'target_symbol':symbol,'gene_count':len(frame.columns),'contrasts':summary,'direct_modified_vs_parent_target':direct.loc[target].to_dict()}
    write_json(out/'analysis_results.json',result)
    (out/'figure_legends.txt').write_text(f"Figure 1: processed-count reconstruction of {cfg['source']['anchor_figure']}, DOI {cfg['source']['doi']}. Gene-level PyDESeq2, configured design and contrasts, Cook refitting, independent filtering disabled. Thresholds: |log2FC| > {threshold['abs_log2fc']}, raw P < {raw_p}, BH FDR < {threshold['fdr']}. Figure 2: new exploratory dose, threshold and subgroup sensitivity analyses. Target expression is model-derived; non-target DEGs combine possible direct and indirect responses. The direct target contrast is not an equivalence test. Sample counts and source tables are exported separately.\n",encoding='utf-8')
    print('RNA-seq analysis completed',flush=True)
