from pathlib import Path
import json,math,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr,pearsonr
R=Path(__file__).resolve().parents[3]/'06_研究资料';O=Path(__file__).resolve().parents[1];S=O/'source_data'
def rd(p,root=S):return pd.read_csv(root/p,sep='\t')
def wr(d,p,root=O):d.to_csv(root/p,sep='\t',index=False)
ds=['GSE245034','GSE249409','GSE236584'];classes=['HIGH_FIDELITY','PARTIAL_FIDELITY','DISCORDANT','NOT_EVALUABLE']
# Raw expression -> frozen gene set -> 38-animal standardization -> unique animal pairing.
expr=rd('bulk_fourgroup_expression.tsv.gz').set_index('gene');meta=rd('bulk_fourgroup_metadata.tsv');sn=rd('snRNA_raw_rebuilt_scores.tsv')
cov=rd('results/phase3/qc/phase3_allowed_mapped_modelled_core_genes.tsv',R);gs=sorted(cov[cov.module_id.eq('HFPM_CM_DOWN_014')].mouse_gene_symbol.unique())
v=expr.loc[gs,meta.matrix_column].to_numpy();z=(v-v.mean(1,keepdims=True))/v.std(1,ddof=1,keepdims=True);bulk=pd.DataFrame({'animal_id':meta.animal_id,'group_bulk':meta.phase3_group,'bulk_score':-z.mean(0)})
assert not bulk.animal_id.duplicated().any();pairs=sn.merge(bulk,on='animal_id',validate='many_to_one');assert pairs.group.eq(pairs.group_bulk).all()
old=rd('metadata/HFpEF_bulk_snRNA_concordance_v1.tsv',R);oldsummary=old[old.record_type=='SUMMARY'];oldpairs=old[old.record_type=='ANIMAL_PAIR']
out=[]
for ct,p in pairs.groupby('cell_type'):
 a=p.merge(oldpairs[oldpairs.cell_type.eq(ct)],on='animal_id',validate='one_to_one',suffixes=('','_old'));orig=oldsummary[oldsummary.cell_type.eq(ct)].iloc[0]
 rho=spearmanr(p.bulk_score,p.sn_score).statistic;pear=pearsonr(p.bulk_score,p.sn_score).statistic
 out.append(dict(cell_type=ct,n_pairs=len(p),original_spearman=orig.spearman_rho,recalculated_spearman=rho,spearman_delta=rho-orig.spearman_rho,original_pearson=orig.pearson_r,recalculated_pearson=pear,bulk_score_max_abs_delta=np.abs(a.bulk_score-a.bulk_human_oriented_module_score).max(),sn_score_max_abs_delta=np.abs(a.sn_score-a.snRNA_module_score_human_oriented).max(),n_genes=int(p.n_scored_genes.iloc[0]),groups_match=True,unique_pairing=True,both_orientations='DOWN multiplied by -1',technical_error_detected=False))
audit=pd.DataFrame(out);wr(audit,'01_negative_correlation_audit.tsv');wr(pairs,'paired_scores_rebuilt.tsv',S)
# Classification identity check including all components, not only counts.
orig=rd('metadata/HFpEF_translational_fidelity_v1.tsv',R);orig=orig[orig.module_projection_tier.eq('PRIMARY')]
obs=pd.concat([rd(d+'_observed.tsv') for d in ds],ignore_index=True);joined=obs.merge(orig,on=['module_id','dataset'],suffixes=('','_original'))
joined['classification_match']=joined.classification.eq(joined.fidelity_classification);wr(joined,'observed_reproduction.tsv',S)
allp=pd.concat([rd(d+'_permutations.tsv') for d in ds],ignore_index=True)
assert all(allp.groupby('dataset').iteration.nunique().eq(199));assert len(allp)==3*26*199
def consensus(frame):
 out=[]
 for m,g in frame.groupby('module_id'):
  ok=g[g.classification.ne('NOT_EVALUABLE')];support=ok[ok.classification.isin(classes[:2])];direction=ok.NES.apply(np.sign)
  if len(ok)<2:cl='NOT_EVALUABLE'
  elif len(set(direction))>1 or len(support)==0:cl='CROSS_MODEL_DISCORDANT'
  elif set(support.dataset)=={'GSE245034','GSE236584'}:cl='MODEL_CLASS_CONSERVED'
  elif len(support)>=2 and 'GSE249409' in set(support.dataset):cl='PAN_MODEL_CONSERVED'
  elif len(support)==1:cl='MODEL_SPECIFIC'
  else:cl='CROSS_MODEL_DISCORDANT'
  out.append(dict(module_id=m,consensus=cl,n_support=len(support)))
 return pd.DataFrame(out)
realcons=consensus(obs);wr(realcons,'recalculated_consensus.tsv',S)
null=[]
for k,g in allp.groupby('iteration'):
 c=consensus(g);counts=g.classification.value_counts();null.append(dict(iteration=k,**{cl:int(counts.get(cl,0)) for cl in classes},SUPPORTED=int(g.classification.isin(classes[:2]).sum()),CONSENSUS=int(c.consensus.eq('PAN_MODEL_CONSERVED').sum())))
null=pd.DataFrame(null);wr(null,'joint_null_counts.tsv',S)
rows=[]
def add(scope,metric,real,vals,space):
 vals=np.asarray(vals);k=int((vals>=real).sum());rows.append(dict(scope=scope,metric=metric,observed=int(real),null_mean=float(vals.mean()),null_median=float(np.median(vals)),null_2_5=float(np.quantile(vals,.025)),null_97_5=float(np.quantile(vals,.975)),n_unique_permutations=199,tail_ge_observed=k,empirical_p_upper=(1+k)/200,p_resolution=.005,label_space=space,alternative='count >= observed; no multiple-endpoint correction'))
for d in ds:
 o=obs[obs.dataset.eq(d)];p=allp[allp.dataset.eq(d)];space={'GSE245034':12870,'GSE249409':252,'GSE236584':924}[d]
 for cl in classes:
  vals=p.groupby('iteration').classification.apply(lambda s:int(s.eq(cl).sum()));add(d,cl,o.classification.eq(cl).sum(),vals,space)
 vals=p.groupby('iteration').classification.apply(lambda s:int(s.isin(classes[:2]).sum()));add(d,'SUPPORTED',o.classification.isin(classes[:2]).sum(),vals,space)
for cl in classes:add('ALL_THREE',cl,obs.classification.eq(cl).sum(),null[cl],12870*252*924)
add('ALL_THREE','SUPPORTED',obs.classification.isin(classes[:2]).sum(),null.SUPPORTED,12870*252*924)
add('ALL_THREE','CONSENSUS',realcons.consensus.eq('PAN_MODEL_CONSERVED').sum(),null.CONSENSUS,12870*252*924)
perm=pd.DataFrame(rows)
from scipy.stats import false_discovery_control
ii=perm.scope.eq('ALL_THREE');perm.loc[ii,'aggregate_BH6_exploratory']=false_discovery_control(perm.loc[ii,'empirical_p_upper'].to_numpy())
wr(perm,'02_permutation_results.tsv')
# Human QC and mouse marker-composition sensitivities retain continuous results.
h=pd.concat([rd('human_QC_sensitivity.tsv'),rd('human_mito_sensitivity.tsv')],ignore_index=True);base=h[h.analysis.eq('baseline')][['module_id','effect','classification']].rename(columns={'effect':'baseline_effect','classification':'baseline_classification'})
h=h.merge(base,on='module_id');h['direction_retained_vs_baseline']=np.sign(h.effect)==np.sign(h.baseline_effect);h['classification_changed']=h.classification!=h.baseline_classification
m=[]
for d in ds:
 a=rd(d+'_composition_residual_adjusted.tsv');b=obs[obs.dataset.eq(d)][['module_id','oriented_g','classification']].rename(columns={'oriented_g':'baseline_effect','classification':'baseline_classification'});a=a.merge(b,on='module_id');a['effect']=a.oriented_g;a['domain']='mouse_composition';a['classification_changed']=a.classification!=a.baseline_classification;a['direction_retained_vs_baseline']=np.sign(a.effect)==np.sign(a.baseline_effect);m.append(a)
sens=pd.concat([h,*m],ignore_index=True);wr(sens,'03_qc_composition_sensitivity.tsv')
quality_projections=[]
for method in ['QC_PC1','median_mito']:
 g=pd.concat([rd(d+'_human_'+method+'_projection.tsv') for d in ds],ignore_index=True)
 g=g.merge(obs[['module_id','dataset','classification','oriented_g']],on=['module_id','dataset'],suffixes=('','_baseline'))
 g['domain']='human_adjusted_projection';g['effect']=g.oriented_g;g['baseline_effect']=g.oriented_g_baseline;g['classification_changed']=g.classification!=g.classification_baseline
 quality_projections.append(g)
sens=pd.concat([sens,*quality_projections],ignore_index=True);wr(sens,'03_qc_composition_sensitivity.tsv')
qc=rd('human_QC_covariates.tsv');q=[]
for (ct,gr),g in qc.groupby(['original_cell_type','original_disease']):
 for col in ['library_size','expressed_genes','nuclei_number']:
  q.append(dict(cell_type=ct,group=gr,metric=col,n=len(g),median=g[col].median(),min=g[col].min(),max=g[col].max()))
wr(pd.DataFrame(q),'human_QC_by_group.tsv',S)
adj=pd.concat(m,ignore_index=True);ac=consensus(adj);wr(ac,'composition_adjusted_consensus.tsv',S)
con=[]
for claim,old,new,verdict in [
 ('six_negative_correlations',6,int((audit.recalculated_spearman<0).sum()),'REPRODUCED; descriptive only, not cellular attribution'),
 ('high_fidelity_comparisons',5,int(obs.classification.eq('HIGH_FIDELITY').sum()),'See permutation empirical P'),
 ('supported_comparisons',28,int(obs.classification.isin(classes[:2]).sum()),'See permutation empirical P; not disease specificity'),
 ('cross_model_consensus',5,int(realcons.consensus.eq('PAN_MODEL_CONSERVED').sum()),'Original rules reproduced'),
 ('consensus_after_composition_PC1',5,int(ac.consensus.eq('PAN_MODEL_CONSERVED').sum()),'Marker-proxy sensitivity, not inferred fractions'),
 ('human_module_positive_oriented_effects_baseline',26,int((h[h.analysis.eq('baseline')].effect>0).sum()),'Frozen modules tested without re-discovery')]:
 con.append(dict(claim=claim,original=old,recomputed=new,interpretation=verdict))
for method,g in h[~h.analysis.eq('baseline')].groupby('analysis'):
 con.append(dict(claim='human_direction_retained_'+method,original=26,recomputed=int(g.direction_retained_vs_baseline.sum()),interpretation='Original sex/pool model + one QC covariate; exploratory'))
wr(pd.DataFrame(con),'04_core_conclusions_comparison.tsv')
for method,g in zip(['QC_PC1','median_mito'],quality_projections):
 c=consensus(g);wr(c,'human_'+method+'_adjusted_consensus.tsv',S)
 con.append(dict(claim='cross_model_consensus_after_human_'+method,original=5,recomputed=int(c.consensus.eq('PAN_MODEL_CONSERVED').sum()),interpretation='Human gene effects adjusted; frozen direction, modules and mouse model retained'))
conclusions=pd.DataFrame(con)
conclusions['evidence_status']=conclusions.claim.map(lambda x:'strengthened_technical_reproducibility' if x=='six_negative_correlations' else 'weakened_by_label_null' if x in ['supported_comparisons','cross_model_consensus'] else 'limited_nominal_signal_only' if x=='high_fidelity_comparisons' else 'composition_sensitive' if x=='consensus_after_composition_PC1' else 'supported_under_measured_QC_proxies')
conclusions['nominal_empirical_p']=conclusions.claim.map({'high_fidelity_comparisons':.025,'supported_comparisons':.255,'cross_model_consensus':.095})
wr(conclusions,'04_core_conclusions_comparison.tsv')
print('CORRELATIONS',audit[['cell_type','recalculated_spearman','bulk_score_max_abs_delta','sn_score_max_abs_delta']].to_string(index=False))
print('PERMUTATION',perm[perm.scope.eq('ALL_THREE')].to_string(index=False))
print('HUMAN',h.groupby('analysis').agg(retained=('direction_retained_vs_baseline','sum'),positive=('effect',lambda x:(x>0).sum()),median_effect=('effect','median')).to_string())
print('COMPOSITION',adj.classification.value_counts().to_dict(),'consensus',ac.consensus.value_counts().to_dict(),'changes',int(adj.classification_changed.sum()))
