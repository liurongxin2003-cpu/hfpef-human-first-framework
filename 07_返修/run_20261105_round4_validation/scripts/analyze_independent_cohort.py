"""Frozen 26-module validation from complete per-sample kallisto abundances."""
from pathlib import Path
import pandas as pd,numpy as np,json,sys
from scipy import stats
from statsmodels.stats.multitest import multipletests
from quant_utils import read_run_info
O=Path(__file__).resolve().parents[1];D=O/'02_validation';meta=pd.read_csv(D/'independent_sample_manifest.tsv',sep='\t');meta=meta[meta.cohort.eq('PRJEB62450')].copy();mods=pd.read_csv(D/'frozen_26_modules.tsv',sep='\t')
mp=pd.read_csv(O/'01_candidates/reference/transcript_gene_symbol_map.tsv',sep='\t',keep_default_na=False);mp['stable_gene']=mp.ensembl_gene_id.str.split('.').str[0]
symcounts=mp[mp.gene_symbol.ne('')].groupby('gene_symbol').stable_gene.nunique();valid=set(symcounts[symcounts.eq(1)].index);mp=mp[mp.gene_symbol.isin(valid)]
mapping=[];arrays=[];metrics=[]
if '--from-gene-table' in sys.argv:
 genes=pd.read_csv(D/'Inacio_gene_abundances.tsv.gz',sep='\t',index_col=0)
 metrics=pd.read_csv(D/'Inacio_quantification_metrics.tsv',sep='\t').to_dict('records')
 assert {x['run_accession'] for x in metrics}==set(meta.run_accession)
 assert all(x['ENA_reads']==x['processed_reads'] for x in metrics)
else:
 for _,r in meta.iterrows():
  path=D/'kallisto'/r.run_accession
  j=read_run_info(path/'run_info.json');assert j['n_processed']==int(r.read_count),(r.run_accession,j['n_processed'],r.read_count)
  ab=pd.read_csv(path/'abundance.tsv',sep='\t');ab=ab.merge(mp,left_on='target_id',right_on='transcript_id',how='inner',validate='one_to_one')
  g=ab.groupby('gene_symbol')[['tpm','est_counts']].sum();g.columns=[r.run_accession+'_TPM',r.run_accession+'_estimated_counts'];arrays.append(g)
  metrics.append(dict(run_accession=r.run_accession,sample=r.sample_title,group=r.group,ENA_reads=int(r.read_count),processed_reads=j['n_processed'],pseudoaligned_reads=j['n_pseudoaligned'],pseudoaligned_percent=j['p_pseudoaligned'],unique_percent=j.get('p_unique',np.nan),quantifier='kallisto 0.46.1',single_end_mean=200,single_end_sd=20))
 genes=pd.concat(arrays,axis=1).fillna(0);genes.to_csv(D/'Inacio_gene_abundances.tsv.gz',sep='\t',compression='gzip');pd.DataFrame(metrics).to_csv(D/'Inacio_quantification_metrics.tsv',sep='\t',index=False)
tpm=genes[[r+'_TPM' for r in meta.run_accession]];tpm.columns=meta.run_accession;log=np.log2(tpm+1);sd=log.std(axis=1,ddof=1);available=(tpm.ge(1).sum(axis=1)>=4)&sd.gt(0);Z=log.sub(log.mean(axis=1),axis=0).div(sd.replace(0,np.nan),axis=0)
cases=meta.loc[meta.group.eq('HFpEF'),'run_accession'].tolist();refs=meta.loc[meta.group.eq('surgical_reference'),'run_accession'].tolist();results=[];scores=[];gene_records=[]
for _,m in mods.iterrows():
 core=m.core_genes.split(';');kept=[g for g in core if g in Z.index and available.loc[g]];fraction=len(kept)/len(core)
 for g in core:gene_records.append(dict(module_id=m.module_id,gene_symbol=g,reference_unique=g in valid,measured=g in kept,reason='included' if g in kept else 'ambiguous_gene_symbol' if g in symcounts.index and symcounts.loc[g]!=1 else 'missing_reference_symbol' if g not in valid else 'low_abundance_or_zero_variance'))
 row=dict(cohort='PRJEB62450',module_id=m.module_id,label=m.human_readable_label,cell_origin=m.cell_type,human_direction=m.direction,n_HFpEF=len(cases),n_reference=len(refs),reference_type='aortic stenosis surgical referent',core_genes=len(core),reference_mapped=sum(g in valid for g in core),scored_genes=len(kept),coverage=fraction)
 if len(kept)<15 or fraction<.6:row.update(status='NOT_EVALUABLE',reason='fewer_than_15_genes' if len(kept)<15 else 'coverage_below_60percent');results.append(row);continue
 score=Z.loc[kept].mean(axis=0)*(-1 if m.direction=='DOWN' else 1);a=score[cases].values;b=score[refs].values;diff=a.mean()-b.mean();se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b));df=(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))**2/((a.var(ddof=1)/len(a))**2/(len(a)-1)+(b.var(ddof=1)/len(b))**2/(len(b)-1));crit=stats.t.ppf(.975,df)
 pooled=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2));hedges=(1-3/(4*(len(a)+len(b)-2)-1))*diff/pooled
 row.update(status='EVALUABLE',reason='',mean_HFpEF=a.mean(),mean_reference=b.mean(),effect=diff,ci_low=diff-crit*se,ci_high=diff+crit*se,welch_df=df,p=stats.ttest_ind(a,b,equal_var=False).pvalue,hedges_g=hedges,direction_concordant=bool(diff>0));results.append(row)
 for sid,value in score.items():scores.append(dict(module_id=m.module_id,run_accession=sid,oriented_module_score=value))
out=pd.DataFrame(results);out['BH_q']=np.nan;ok=out.status.eq('EVALUABLE');out.loc[ok,'BH_q']=multipletests(out.loc[ok,'p'],method='fdr_bh')[1]
out.to_csv(D/'Inacio_all26_module_validation.tsv',sep='\t',index=False,na_rep='NA');pd.DataFrame(scores).merge(meta,on='run_accession',validate='many_to_one').to_csv(D/'Inacio_module_sample_scores.tsv',sep='\t',index=False);pd.DataFrame(gene_records).to_csv(D/'Inacio_core_gene_coverage.tsv',sep='\t',index=False)
summary=dict(cohort='PRJEB62450',n_HFpEF=len(cases),n_aortic_stenosis_referents=len(refs),evaluable=int(ok.sum()),direction_concordant=int(out.loc[ok,'direction_concordant'].sum()),BH_significant=int((out.BH_q<.05).sum()),BH_significant_concordant=int(((out.BH_q<.05)&out.direction_concordant.eq(True)).sum()),BH_significant_opposite=int(((out.BH_q<.05)&out.direction_concordant.eq(False)).sum()),non_evaluable=out.loc[~ok,'module_id'].tolist(),total_processed_reads=sum(x['processed_reads'] for x in metrics));(D/'independent_validation_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
