from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
O=Path(sys.argv[2]) if len(sys.argv)>2 else root/'07_返修/run_20261209_R2_final/01_Targeted_Analysis'
R=root/'06_研究资料'
V=root/'07_返修/run_20261104_core_v1'
U=root/'07_返修/run_20261104_core_v2/04_unified_reference'
def read(p): return pd.read_csv(p,sep='\t')
def save(rows, folder, name):
    dest=O/folder
    dest.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(dest/name,sep='\t',index=False)
meta=read(R/'metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv').set_index('sample_id')
q2=read(R/'results/phase2/qc/mouse_TMM_normalization_factors.tsv').query("dataset == 'GSE245034'").set_index('sample_id')
q3=read(R/'results/phase3/qc/GSE245034_phase3_TMM_factors.tsv').set_index('sample_id')
e2=read(R/'results/phase2/mouse_expression/GSE245034_voom_logCPM.tsv.gz').set_index('mouse_gene_symbol')
e3=read(R/'results/phase3/expression/GSE245034_four_group_voom_logCPM.tsv.gz').set_index('mouse_gene_symbol')
re=read(V/'source_data/bulk_fourgroup_expression.tsv.gz').set_index('gene')
re=re.loc[e3.index,meta.loc[e3.columns,'matrix_column']]
re.columns=e3.columns
print('R1 reconstruction vs original Phase 3 max expression error',abs(re-e3).max().max())
assert np.allclose(re,e3,atol=1e-11,rtol=0)
counts2=read(R/'results/phase2/preflight/counts_formal_contrasts/GSE245034_formal_counts.tsv.gz').set_index('mouse_gene_symbol')
counts3=read(R/'results/phase3/preflight/GSE245034_four_group_counts.tsv.gz').set_index('mouse_gene_symbol')
def count_matrix(counts, ids):
    a=counts.loc[:,meta.loc[ids,'matrix_column']].copy()
    a.columns=ids
    return a
c2=count_matrix(counts2,e2.columns)
c3=count_matrix(counts3,e3.columns)
assert np.allclose(c2.loc[e2.index].sum(),q2.loc[e2.columns,'library_size'])
assert np.allclose(c3.loc[e3.index].sum(),q3.loc[e3.columns,'library_size'])
def logcpm(c,lib,f): return np.log2((c+.5)/(lib*f+1)*1e6)
for c,e,q in [(c2,e2,q2),(c3,e3,q3)]:
    assert np.allclose(logcpm(c.loc[e.index],q.library_size,q.TMM_norm_factor),e,atol=1e-10,rtol=0)
gs=read(R/'results/phase3/qc/phase3_allowed_mapped_modelled_core_genes.tsv')
cover=read(R/'metadata/HFpEF_module_ortholog_coverage_v1.tsv').query("dataset == 'GSE245034'").set_index('module_id')
mods=read(R/'metadata/HFpEF_projection_modules_v1.tsv').set_index('module_id')
old=read(U/'disease_gate_comparison.tsv').set_index(['module_id','scenario'])
def score(x,reference,direction):
    z=(x.sub(x[reference].mean(axis=1),axis=0)).div(x[reference].std(axis=1,ddof=1),axis=0)
    return z.mean(axis=0)*direction
def contrast(sc):
    a=sc[meta.loc[sc.index,'phase3_group'].eq('HFPEF_VEHICLE')]
    b=sc[meta.loc[sc.index,'phase3_group'].eq('CONTROL')]
    n=len(a)+len(b)
    g=(1-3/(4*n-9))*(a.mean()-b.mean())/np.sqrt(((len(a)-1)*a.var()+(len(b)-1)*b.var())/(n-2))
    return a.mean()-b.mean(),g
ids=e2.columns
scenarios=[]
for module in old.index.get_level_values('module_id').unique():
    genes=sorted(gs.loc[gs.module_id.eq(module),'mouse_gene_symbol'].unique())
    assert genes==sorted(set(cover.loc[module,'platform_measured_core_genes_mouse'].split(';'))&set(e2.index))
    assert np.array_equal(c2.loc[genes,ids],c3.loc[genes,ids])
    assert np.array_equal(c2.loc[:,ids].values,c3.loc[c2.index,ids].values)
    direction={'DOWN':-1,'UP':1}[mods.loc[module,'direction']]
    panel=[
        ('phase2_native_16',e2.loc[genes],ids),
        ('replace_filtered_library_totals_only',logcpm(c2.loc[genes],q3.loc[ids,'library_size'],q2.TMM_norm_factor),ids),
        ('unified_16_reference',e3.loc[genes],ids),
        ('phase3_original_38',e3.loc[genes],e3.columns),
    ]
    start=None
    for label,x,ref in panel:
        delta,g=contrast(score(x,ref,direction))
        if start is None:start=delta
        if (module,label) in old.index:
            assert np.isclose(delta,old.loc[(module,label),'disease_difference'],atol=1e-10,rtol=0)
        scenarios.append(dict(module_id=module,step=label,genes=len(genes),reference_n=len(ref),disease_difference=delta,change_from_phase2=delta-start,oriented_hedges_g=g,score_gate_0_20=delta>=.20))
save(scenarios,'02_Scoring_Reconciliation','scoring_step_comparison.tsv')
drug=read(U/'treatment_unified_reference.tsv')
assert len(drug)==16 and drug.classification.eq(drug.original_classification).all()
save(drug[['module_id','drug','scenario','disease_difference','disease_gate','classification','original_classification']],
     '02_Scoring_Reconciliation','saved_treatment_class_comparison.tsv')
save(pd.DataFrame({'sample_id':ids,'animal_id':meta.loc[ids,'animal_id'].values,'phase2_library_size':q2.library_size.values,
    'phase3_library_size':q3.loc[ids,'library_size'].values,'phase2_tmm':q2.TMM_norm_factor.values,'phase3_tmm':q3.loc[ids,'TMM_norm_factor'].values}),
    '02_Scoring_Reconciliation','normalization_inputs.tsv')
print('Filter retained',len(e2),len(e3),'shared',len(e2.index.intersection(e3.index)))
print(pd.DataFrame(scenarios).query("module_id == 'HFPM_EC1_DOWN_008'").to_string(index=False))
sn=read(R/'metadata/HFpEF_bulk_snRNA_concordance_v1.tsv')
pairs=sn.query("record_type == 'ANIMAL_PAIR'").copy()
summary=sn.query("record_type == 'SUMMARY'").set_index('cell_type')
print('paired columns',pairs.columns.tolist())
names=meta.reset_index().set_index('animal_id').loc[list(dict.fromkeys(pairs.animal_id)),'sample_id'].tolist()
assert len(names)==8
genes=sorted(gs.loc[gs.module_id.eq('HFPM_CM_DOWN_014'),'mouse_gene_symbol'].unique())
x=e3.loc[genes]
original=score(x,e3.columns,-1)
matched=score(x,names,-1)
by_id=meta.reset_index().set_index('animal_id').sample_id
corr=[]
for cell,g in pairs.groupby('cell_type'):
    assert len(g)==g.animal_id.nunique()==8
    idx=by_id.loc[g.animal_id]
    expected=summary.loc[cell,'spearman_rho']
    r0=spearmanr(original[idx],g.snRNA_module_score_human_oriented).statistic
    r1=spearmanr(matched[idx],g.snRNA_module_score_human_oriented).statistic
    assert np.allclose(original[idx],g.bulk_human_oriented_module_score,atol=1e-10,rtol=0)
    assert np.isclose(r0,expected)
    corr.append(dict(compartment=cell,n_pairs=len(g),bulk_genes=len(genes),rho_original_38=r0,rho_matched_8=r1,delta_rho=r1-r0))
    pairs.loc[g.index,'bulk_8_reference_score']=matched[idx].values
save(corr,'03_Matched_Animal_Rescoring','matched_correlations_comparison.tsv')
save(pairs[['cell_type','animal_id','bulk_human_oriented_module_score','bulk_8_reference_score','snRNA_module_score_human_oriented']],
     '03_Matched_Animal_Rescoring','matched_animal_scores.tsv')
print(pd.DataFrame(corr).to_string(index=False))
r4=read(root/'07_返修/run_20261105_round4_validation/04_manuscript/tables/R4_Exclude236584.tsv')
r2=read(root/'07_返修/run_20261105_round4_validation/04_manuscript/tables/R2_ClassEvidence.tsv')
selected=r4.loc[r4.n_support.eq(2),'module_id']
assert len(selected)==8
c=r2[r2.module_id.isin(selected)&r2.dataset.isin(['GSE245034','GSE249409'])].pivot(index='module_id',columns='dataset',values='classification')
c.insert(0,'representative_pathway',mods.loc[c.index,'representative_pathway'])
save(c.reset_index(),'02_Scoring_Reconciliation','two_cohort_supported_modules.tsv')
print(c.to_string())

