#!/usr/bin/env python3
"""Compare completed example runs against the original numeric reference results."""
from pathlib import Path
import argparse
import json
import math


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cytosol-output',type=Path,required=True)
    p.add_argument('--rnaseq-output',type=Path,required=True)
    args=p.parse_args()
    expected=json.loads((Path(__file__).resolve().parents[1]/'references/expected-results.json').read_text(encoding='utf-8'))
    cy=json.loads((args.cytosol_output/'results/validation_results.json').read_text(encoding='utf-8'))
    rn=json.loads((args.rnaseq_output/'results/analysis_results.json').read_text(encoding='utf-8'))
    checks=[]
    def close(label,a,b,tolerance):
        if not math.isclose(a,b,abs_tol=tolerance,rel_tol=tolerance):raise AssertionError(f'{label}: {a} != {b}')
        checks.append({'metric':label,'observed':a,'expected':b})
    for seq,qs in expected['cytosol'].items():
        for q,reference in qs.items():
            for name in ['macro_MAE_model','macro_MAE_baseline','mean_MAE_improvement']:
                close(seq+'/'+q+'/'+name,cy[seq][q][name],reference[name],1e-8)
            for i,v in enumerate(reference['improvement_CI95_bootstrap_experiments']):
                close(seq+'/'+q+'/bootstrap_bound_'+str(i),cy[seq][q]['improvement_CI95_bootstrap_experiments'][i],v,1e-8)
    close('tested_gene_count',rn['gene_count'],expected['rnaseq']['gene_count'],0)
    for reference in expected['rnaseq']['contrasts']:
        observed=next(row for row in rn['contrasts'] if row['group']==reference['group'])
        for name in ['non_target_DEG','non_target_up','non_target_down','n_treated','n_control']:
            close(reference['group']+'/'+name,observed[name],reference[name],0)
        for name in ['target_log2FC','target_relative_expression_model_percent']:
            close(reference['group']+'/'+name,observed[name],reference[name],1e-6)
    close('direct_target_log2FC',rn['direct_modified_vs_parent_target']['log2FoldChange'],expected['rnaseq']['direct_target']['log2FoldChange'],1e-6)
    print(json.dumps({'status':'passed','numeric_checks':len(checks),'checks':checks},indent=2))


if __name__=='__main__':main()
