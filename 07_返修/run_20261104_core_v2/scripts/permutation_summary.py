from pathlib import Path
import math,json
import numpy as np,pandas as pd
from scipy.stats import beta,false_discovery_control
from common import consensus,CLASSES
O=Path(__file__).resolve().parents[1];D=O/'02_permutation';V1=O.parent/'run_20261104_core_v1'
datasets=['GSE245034','GSE249409','GSE236584'];records={};observed={};counts={};meta=[];summary=[];module_tests=[]
for ds in datasets:
 a=pd.read_csv(D/f'{ds}_allocations.tsv',sep='\t');r=pd.read_csv(D/f'{ds}_module_results.tsv',sep='\t');expected={'GSE245034':1000,'GSE249409':252,'GSE236584':924}[ds];assert len(r)==expected*26 and r.draw.nunique()==expected
 real=r[r.is_observed_allocation].groupby('module_id',sort=False).first().reset_index();assert len(real)==26
 # Repeated observed allocation in random sampling is retained in the null draws.
 null=r[r.draw>1] if ds=='GSE245034' else r
 ct=null.groupby('draw').classification.value_counts().unstack(fill_value=0).reindex(columns=CLASSES,fill_value=0);ct['SUPPORTED']=ct[CLASSES[:2]].sum(axis=1);counts[ds]=ct
 for metric in [*CLASSES,'SUPPORTED']:
  true=int(real.classification.isin(CLASSES[:2]).sum()) if metric=='SUPPORTED' else int(real.classification.eq(metric).sum());v=ct[metric].to_numpy();k=int((v>=true).sum());n=len(v);exact=ds!='GSE245034';p=k/n if exact else (k+1)/(n+1);lo=float(beta.ppf(.025,k,n-k+1)) if k else 0.;hi=float(beta.ppf(.975,k+1,n-k)) if k<n else 1.
  summary.append(dict(scope=ds,identity='matrix_prefix_original',metric=metric,observed=true,null_mean=float(v.mean()),tail_count=k,n_allocations=n,n_unique_allocations=int(a.allocation_id.nunique()),test='EXACT' if exact else 'MONTE_CARLO',p=p,p_resolution=1/n if exact else 1/(n+1),MC_tail_CI_low=np.nan if exact else lo,MC_tail_CI_high=np.nan if exact else hi))
 for mid,g in real.groupby('module_id'):
  u=null[null.module_id==mid];o=g.iloc[0];kk=int((u.composite>=o.composite).sum());nn=len(u);exact=ds!='GSE245034'
  cp=np.nan if o.classification=='NOT_EVALUABLE' or not np.isfinite(o.composite) else kk/nn if exact else (kk+1)/(nn+1)
  module_tests.append(dict(dataset=ds,module_id=mid,original_class=o.classification,original_composite=o.composite,null_High_frequency=float(u.classification.eq('HIGH_FIDELITY').mean()),empirical_composite_right_tail_p=cp,test='EXACT' if exact else 'MONTE_CARLO',n_allocations=nn))
 records[ds]=r;observed[ds]=real
 meta.append(dict(dataset=ds,full_label_space={'GSE245034':12870,'GSE249409':252,'GSE236584':924}[ds],computed_allocations=expected,n_unique_allocations=int(a.allocation_id.nunique()),original_allocations_in_file=int(a.is_observed_allocation.sum()),enrichment_rng='same original tag=0 for every allocation; fgseaMultilevel 1.38.0',group_design='independent animals, original group-only design; fixed group sizes'))
pd.DataFrame(meta).to_csv(D/'allocation_counts_and_resolution.tsv',sep='\t',index=False)
mt=pd.DataFrame(module_tests)
def bh_na(s):
 a=s.to_numpy();out=np.full(len(a),np.nan);ok=np.isfinite(a);out[ok]=false_discovery_control(a[ok]);return out
mt['composite_BH_within_dataset']=mt.groupby('dataset').empirical_composite_right_tail_p.transform(bh_na);mt.to_csv(D/'all_module_null_calibration.tsv',sep='\t',index=False)
# Joint null: actual independent random allocations from the full within-dataset spaces.
# GSE245034 draws 2..1000 already uniformly sample its full orbit with replacement.
rng=np.random.default_rng(2026110403);chosen={'GSE245034':np.arange(2,1001),'GSE249409':rng.integers(1,253,999),'GSE236584':rng.integers(1,925,999)}
joint=[];drawrows=[]
for k in range(999):
 parts=[]
 for ds in datasets:
  g=records[ds][records[ds].draw.eq(chosen[ds][k])];parts.append(g);drawrows.append(dict(joint_draw=k+1,dataset=ds,source_draw=int(chosen[ds][k]),allocation_id=int(g.allocation_id.iloc[0])))
 f=pd.concat(parts,ignore_index=True);c=consensus(f);two=f[f.dataset!='GSE236584'];ct=consensus(two)
 joint.append(dict(draw=k+1,**{cl:int(f.classification.eq(cl).sum()) for cl in CLASSES},SUPPORTED=int(f.classification.isin(CLASSES[:2]).sum()),CONSENSUS=int(c.consensus.eq('PAN_MODEL_CONSERVED').sum()),HIGH_TWO_STUDY_DATASETS=int(two.classification.eq('HIGH_FIDELITY').sum()),SUPPORTED_BOTH_STUDY_DATASETS=int(ct.n_support.eq(2).sum())))
joint=pd.DataFrame(joint);joint.to_csv(D/'joint_null_999.tsv',sep='\t',index=False);pd.DataFrame(drawrows).to_csv(D/'joint_source_allocations.tsv',sep='\t',index=False)
orig=pd.concat(observed.values(),ignore_index=True);flip=pd.read_csv(O/'01_group_identity/GSM_treatment_via_description_fidelity.tsv',sep='\t')
for identity,frame in [('matrix_prefix_original',orig),('GSM_treatment_via_description',pd.concat([orig[orig.dataset!='GSE236584'],flip],ignore_index=True))]:
 c=consensus(frame)
 for metric in [*CLASSES,'SUPPORTED','CONSENSUS']:
  real=int(c.consensus.eq('PAN_MODEL_CONSERVED').sum()) if metric=='CONSENSUS' else int(frame.classification.isin(CLASSES[:2]).sum()) if metric=='SUPPORTED' else int(frame.classification.eq(metric).sum());vals=joint[metric];k=int((vals>=real).sum());n=999;p=(1+k)/1000;lo=float(beta.ppf(.025,k,n-k+1)) if k else 0.;hi=float(beta.ppf(.975,k+1,n-k)) if k<n else 1.
  summary.append(dict(scope='ALL_THREE',identity=identity,metric=metric,observed=real,null_mean=float(vals.mean()),tail_count=k,n_allocations=n,n_unique_allocations=999,test='MONTE_CARLO_JOINT_FULL_ORBITS',p=p,p_resolution=.001,MC_tail_CI_low=lo,MC_tail_CI_high=hi))
two=orig[orig.dataset!='GSE236584'];c=consensus(two)
for metric,real in [('HIGH_TWO_STUDY_DATASETS',int(two.classification.eq('HIGH_FIDELITY').sum())),('SUPPORTED_BOTH_STUDY_DATASETS',int(c.n_support.eq(2).sum()))]:
 v=joint[metric];k=int((v>=real).sum());summary.append(dict(scope='EXCLUDE_GSE236584',identity='two_same_study_datasets',metric=metric,observed=real,null_mean=float(v.mean()),tail_count=k,n_allocations=999,test='MONTE_CARLO',p=(1+k)/1000,p_resolution=.001))
s=pd.DataFrame(summary);s['BH6_aggregate_exploratory']=np.nan
for identity in ['matrix_prefix_original','GSM_treatment_via_description']:
 ix=(s.scope=='ALL_THREE')&(s.identity==identity);s.loc[ix,'BH6_aggregate_exploratory']=false_discovery_control(s.loc[ix,'p'].to_numpy())
ix=s.scope.isin(datasets)&s.metric.eq('HIGH_FIDELITY');s.loc[ix,'BH3_dataset_High_count_exploratory']=false_discovery_control(s.loc[ix,'p'].to_numpy())
s.to_csv(D/'expanded_permutation_results.tsv',sep='\t',index=False)
old=pd.read_csv(V1/'02_permutation_results.tsv',sep='\t');cmp=s[s.identity=='matrix_prefix_original'].merge(old,on=['scope','metric'],suffixes=('_second','_first'));cmp.to_csv(D/'first199_vs_second_comparison.tsv',sep='\t',index=False)
print(s[(s.metric=='HIGH_FIDELITY')|(s.scope=='ALL_THREE')].to_string(index=False))
