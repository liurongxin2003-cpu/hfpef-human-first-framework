"""Round3: only hEHT interval review and additional frozen cell-resolved modules.
No permutation reruns, source QC, annotation refits, or gene-set reselection.
"""
from pathlib import Path
import json,gzip,hashlib,shutil
import numpy as np,pandas as pd,h5py
from scipy import sparse,stats
ROOT=Path(__file__).resolve().parents[3]
R=ROOT/'06_研究资料';O=ROOT/'07_返修/run_20261105_round3_delivery'
read=lambda p:pd.read_csv(p,sep='\t')
write=lambda d,p:d.to_csv(p,sep='\t',index=False,na_rep='NA')
def effect(a,b):
    a=np.asarray(a);b=np.asarray(b);delta=a.mean()-b.mean();v1=a.var(ddof=1)/len(a);v2=b.var(ddof=1)/len(b);se=np.sqrt(v1+v2)
    df=(v1+v2)**2/(v1*v1/(len(a)-1)+v2*v2/(len(b)-1)) if se else np.nan
    ci=stats.t.ppf(.975,df)*se if se else 0
    return dict(n_a=len(a),n_b=len(b),mean_a=a.mean(),mean_b=b.mean(),mean_difference=delta,welch_ci_low=delta-ci,welch_ci_high=delta+ci,welch_df=df)

# All original observations and intervals retained, with an additional t interval
# and exhaustive leave-one-tissue range. No outlier is deleted from the primary.
scores=read(R/'results/phase4/projection/GSE329125_sample_module_scores_v1.tsv')
old=read(R/'results/phase4/projection/GSE329125_module_score_contrasts_v1.tsv')
write(scores,O/'01_hEHT/individual_tissue_scores.tsv');write(old,O/'01_hEHT/original_saved_intervals.tsv')
rows=[];loo=[]
contrasts=[('HFPEF','CTRL'),('HFPEF_SGLT2I','HFPEF'),('HFPEF_SGLT2I','CTRL'),('FIBRO','CTRL')]
for mod,d in scores.groupby('module_id',sort=False):
 for a,b in contrasts:
    aa=d[d.group==a];bb=d[d.group==b]
    if aa.empty or bb.empty:continue
    values=effect(aa.human_oriented_module_score,bb.human_oriented_module_score)
    base=values['mean_difference']
    for s in pd.concat([aa,bb]).itertuples():
        ac=aa[aa.sample_id!=s.sample_id];bc=bb[bb.sample_id!=s.sample_id]
        delta=ac.human_oriented_module_score.mean()-bc.human_oriented_module_score.mean()
        loo.append(dict(module_id=mod,group_a=a,group_b=b,omitted_tissue=s.sample_id,mean_difference=delta,primary_difference=base))
    vv=[x['mean_difference'] for x in loo if x['module_id']==mod and x['group_a']==a and x['group_b']==b]
    rows.append(dict(module_id=mod,group_a=a,group_b=b,**values,leave_one_min=min(vv),leave_one_max=max(vv),direction_retained_all_omissions=all(np.sign(x)==np.sign(base) for x in vv)))
write(pd.DataFrame(rows),O/'01_hEHT/hEHT_interval_review.tsv');write(pd.DataFrame(loo),O/'01_hEHT/hEHT_leave_one_tissue.tsv')
with gzip.open(R/'data/processed/phase4_hET/GSE329125_series_matrix.txt.gz','rt',encoding='utf-8',errors='replace') as f:
    evidence=[x.rstrip() for x in f if x.startswith(('!Series_overall_design','!Series_pubmed_id','!Sample_characteristics_ch1'))]
(O/'01_hEHT/GEO_experimental_conditions.txt').write_text('\n'.join(evidence),encoding='utf-8')
write(pd.DataFrame([dict(field='drug',value='empagliflozin',source='GSE329125 Sample_characteristics_ch1'),dict(field='concentration',value='1 micromolar',source='GSE329125 treatment field, HFpEF+SGLT2i samples'),dict(field='disease_medium',value='low-glucose DMEM + 2% AlbuMax + 1 mM L-NAME',source='GSE329125 treatment field'),dict(field='culture_duration',value='two weeks of medium loading',source='GSE329125 Series_overall_design'),dict(field='cell_composition',value='hiPS-CM + hiPS-Epi + HUVEC; strain B7',source='GSE329125 Sample_characteristics_ch1'),dict(field='treatment_timing',value='not independently resolved from series-matrix fields',source='requires source protocol confirmation if timing beyond two-week loading is stated')]),O/'01_hEHT/experimental_conditions.tsv')

# Extension set fixed as the three other original Phase3 modules, before inspecting
# these new scores. Same annotations and formal barcodes; source QC is not rerun.
mods=['HFPM_EC1_DOWN_008','HFPM_FB_DOWN_001','HFPM_FB_DOWN_003']
cov=read(R/'metadata/HFpEF_module_ortholog_coverage_v1.tsv')
cov=cov[(cov.dataset=='GSE245034')&cov.module_id.isin(mods)].set_index('module_id')
genes_by={m:cov.loc[m,'platform_measured_core_genes_mouse'].split(';') for m in mods}
manifest=read(R/'metadata/HFpEF_snRNA_sample_manifest_v1.tsv')
obs=read(R/'results/phase5/atlas/GSE249412_nucleus_metadata_v1.tsv.gz')
obs=obs[obs.formal_retained.astype(bool)].copy()
cts=sorted(obs.cell_type.unique());assert len(cts)==6 and len(obs)==38121
gene_qc=read(R/'results/phase5/qc/gene_qc_v1.tsv.gz')
gene_keep_ids=set(gene_qc.gene_id)
rows=[];coverage=[];input_rows=[]
for sm in manifest.itertuples():
    p=R/'data/raw/GSE249412'/sm.input_file
    with h5py.File(p,'r') as h:
        g=h['matrix'];x=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:])).T.tocsr()
        names=g['features/name'][:].astype('U');ids=g['features/id'][:].astype('U');bars=g['barcodes'][:].astype('U')
    gi={g:i for i,g in enumerate(names)};bi={b:i for i,b in enumerate(bars)}
    keep=np.array([g in gene_keep_ids for g in ids]);assert keep.sum()==len(gene_qc)
    for ct in cts:
        b=obs[(obs.animal_id==sm.animal_id)&(obs.cell_type==ct)].barcode
        ix=np.array([bi[x] for x in b]);xx=x[ix];total=float(xx[:,keep].sum())
        for m in mods:
            gg=[g for g in genes_by[m] if g in gi and keep[gi[g]] and np.count_nonzero(names==g)==1]
            counts=np.asarray(xx[:,[gi[g] for g in gg]].sum(0)).ravel()
            for gene,count in zip(gg,counts):rows.append(dict(module_id=m,cell_type=ct,animal_id=sm.animal_id,group=sm.group,gene=gene,counts=int(count),library_size=total,log1p_CPM=np.log1p(count/total*1e6),n_nuclei=len(ix)))
    input_rows.append(dict(animal_id=sm.animal_id,input_file=sm.input_file,frozen_formal_nuclei=int(obs.animal_id.eq(sm.animal_id).sum())))
    print('Additional fixed-module aggregation',sm.animal_id,flush=True)
raw=pd.DataFrame(rows);write(raw,O/'02_cell_resolved/additional_module_gene_expression.tsv')
score_rows=[];cov_rows=[]
for (m,ct),d in raw.groupby(['module_id','cell_type'],sort=False):
    mat=d.pivot(index='animal_id',columns='gene',values='log1p_CPM')
    valid=mat.notna().all()&mat.gt(0).all()&mat.std(ddof=0).gt(0)
    scored=mat.columns[valid];n=len(scored);human_n=int(cov.loc[m,'human_core_gene_count'])
    eligible=n>=15 and n/human_n>=.60
    zz=(mat[scored]-mat[scored].mean())/mat[scored].std(ddof=0)
    sc=-zz.mean(axis=1) if eligible else pd.Series(np.nan,index=mat.index)
    cov_rows.append(dict(module_id=m,cell_type=ct,human_core_genes=human_n,frozen_mouse_core_genes=len(genes_by[m]),scored_genes=n,coverage_fraction=n/human_n,coverage_pass=eligible,scored_gene_list=';'.join(scored),selection='all8 animals detected, nonconstant; no group-effect selection'))
    for animal,value in sc.items():
        dd=d[d.animal_id==animal].iloc[0];score_rows.append(dict(module_id=m,cell_type=ct,animal_id=animal,group=dd.group,score=value,n_scored_genes=n,n_nuclei=dd.n_nuclei,coverage_pass=eligible))
ss=pd.DataFrame(score_rows);effects=[]
for (m,ct),d in ss.groupby(['module_id','cell_type'],sort=False):
 for a,b,contrast,expected in [('HFPEF_VEHICLE','CONTROL','disease',1),('HFPEF_EMPAGLIFLOZIN','HFPEF_VEHICLE','empagliflozin',-1),('HFPEF_TYA018','HFPEF_VEHICLE','TYA018',-1)]:
    if d.coverage_pass.all():
        ef=effect(d[d.group==a].score,d[d.group==b].score)
        state='WEAK' if abs(ef['mean_difference'])<.2 else ('MATCH' if np.sign(ef['mean_difference'])==expected else 'OPPOSITE')
    else:ef=dict(n_a=2,n_b=2,mean_a=np.nan,mean_b=np.nan,mean_difference=np.nan,welch_ci_low=np.nan,welch_ci_high=np.nan,welch_df=np.nan);state='NOT_EVALUABLE'
    effects.append(dict(module_id=m,cell_type=ct,contrast=contrast,**ef,descriptive_direction=state,coverage_pass=d.coverage_pass.all()))
write(ss,O/'02_cell_resolved/animal_celltype_additional_module_scores.tsv')
write(pd.DataFrame(cov_rows),O/'02_cell_resolved/additional_module_coverage.tsv')
write(pd.DataFrame(effects),O/'02_cell_resolved/additional_module_effects.tsv')
write(pd.DataFrame(input_rows),O/'02_cell_resolved/reused_barcode_manifest.tsv')
print('COVERAGE',pd.DataFrame(cov_rows)[['module_id','cell_type','scored_genes','coverage_fraction','coverage_pass']].to_string(index=False))
print('HET',pd.DataFrame(rows[:0]).shape)
print(pd.read_csv(O/'01_hEHT/hEHT_interval_review.tsv',sep='\t')[['module_id','group_a','group_b','mean_difference','welch_ci_low','welch_ci_high','leave_one_min','leave_one_max']].to_string(index=False))
