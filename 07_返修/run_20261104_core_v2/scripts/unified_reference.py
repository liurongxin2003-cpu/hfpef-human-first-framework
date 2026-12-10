from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd
from common import decide
O=Path(__file__).resolve().parents[1];R=O.parents[1]/'06_研究资料';V1=O.parent/'run_20261104_core_v1';D=O/'04_unified_reference'
def rd(p):return pd.read_csv(R/p,sep='\t')
def wr(d,n):d.to_csv(D/n,sep='\t',index=False)
def seed(t):return int(hashlib.sha256(t.encode()).hexdigest()[:8],16)
def g(a,b):
 n=len(a)+len(b);pv=((len(a)-1)*np.var(a,ddof=1)+(len(b)-1)*np.var(b,ddof=1))/(n-2)
 return (1-3/(4*n-9))*(a.mean()-b.mean())/np.sqrt(pv)
def ci(a):return np.nanquantile(a,[.025,.975])
def score(mat,ref,sign):
 mu=mat[:,ref].mean(1,keepdims=True);sd=mat[:,ref].std(1,ddof=1,keepdims=True);assert (sd>0).all();return ((mat-mu)/sd).mean(0)*sign
def bootstrap_g(a,b,tag):
 rng=np.random.default_rng(seed(tag));values=[]
 for _ in range(2000):
  aa=rng.choice(a,len(a),replace=True);bb=rng.choice(b,len(b),replace=True);values.append(g(aa,bb))
 return ci(values)
e16=rd('results/phase2/mouse_expression/GSE245034_voom_logCPM.tsv.gz').set_index('mouse_gene_symbol')
e38=pd.read_csv(V1/'source_data/bulk_fourgroup_expression.tsv.gz',sep='\t').set_index('gene')
meta=rd('metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv');mt2=rd('metadata/HFpEF_mouse_sample_manifest_v1.tsv');m2=mt2[(mt2.dataset=='GSE245034')&mt2.phase2_included]
assert set(m2.animal_id)==set(meta.loc[meta.phase3_group.isin(['CONTROL','HFPEF_VEHICLE']),'animal_id'])
assert not meta.animal_id.duplicated().any();e38=e38[meta.matrix_column];groups=meta.phase3_group.to_numpy();ref16=np.isin(groups,['CONTROL','HFPEF_VEHICLE']);ref38=np.ones(38,dtype=bool)
orig=rd('metadata/HFpEF_treatment_restoration_v1.tsv');orig=orig[orig.treatment_tier=='PRIMARY']
genes=rd('results/phase3/qc/phase3_allowed_mapped_modelled_core_genes.tsv');mods=rd('metadata/HFpEF_projection_modules_v1.tsv').set_index('module_id');cov=rd('metadata/HFpEF_module_ortholog_coverage_v1.tsv')
base=pd.read_csv(V1/'source_data/GSE245034_observed.tsv',sep='\t').set_index('module_id')
audit=[];scores=[];disease=[];treat=[]
for mid in orig.module_id.unique():
 gs=sorted(genes[genes.module_id.eq(mid)].mouse_gene_symbol.unique());pc=cov[(cov.module_id==mid)&(cov.dataset=='GSE245034')].platform_measured_core_genes_mouse.iloc[0].split(';');phase2gs=sorted(set(pc)&set(e16.index));assert gs==phase2gs
 sign=1 if mods.loc[mid,'direction']=='UP' else -1
 audit.append(dict(module_id=mid,phase2_n_animals=16,phase3_n_animals=38,shared_control_vehicle=16,phase2_n_genes=len(phase2gs),phase3_n_genes=len(gs),gene_sets_identical=True,genes=';'.join(gs),standardization_phase2='16 disease/control',standardization_phase3='38 all four groups'))
 native=score(e16.loc[gs].to_numpy(),np.ones(16,bool),sign);meta16=mt2.set_index('sample_id').loc[e16.columns];ga=meta16.group.to_numpy();a=native[ga=='HFPEF'];b=native[ga=='CONTROL']
 disease.append(dict(module_id=mid,scenario='phase2_native_16',n_genes=len(gs),disease_difference=a.mean()-b.mean(),disease_g=g(a,b),disease_gate=bool(a.mean()-b.mean()>=.2 and abs(g(a,b))>=.5),phase2_original_class=base.loc[mid,'classification']))
 for scenario,ref in [('phase3_original_38',ref38),('unified_16_reference',ref16)]:
  sc=score(e38.loc[gs].to_numpy(),ref,sign);c=sc[groups=='CONTROL'];v=sc[groups=='HFPEF_VEHICLE'];diff=v.mean()-c.mean();dg=g(v,c);gate=np.isfinite(diff) and diff>=.2 and abs(dg)>=.5 and len(gs)>=15
  reasons=[]
  if diff<.2:reasons.append('disease_difference<0.20')
  if abs(dg)<.5:reasons.append('|disease_g|<0.50')
  disease.append(dict(module_id=mid,scenario=scenario,n_genes=len(gs),disease_difference=diff,disease_g=dg,disease_gate=gate,failed_disease_checks=';'.join(reasons),phase2_original_class=base.loc[mid,'classification']))
  for animal,gr,val in zip(meta.animal_id,groups,sc):scores.append(dict(module_id=mid,scenario=scenario,animal_id=animal,group=gr,score=val))
  for drug,grp,contrast in [('EMPAGLIFLOZIN','HFPEF_EMPAGLIFLOZIN','EMPA_VS_VEHICLE'),('TYA018','HFPEF_TYA018','TYA018_VS_VEHICLE')]:
   tr=sc[groups==grp];td=tr.mean()-v.mean();tg=g(tr,v);glo,ghi=bootstrap_g(tr,v,f'score|{mid}|{contrast}');den=abs(v.mean()-c.mean());ri=1-abs(tr.mean()-c.mean())/den
   rng=np.random.default_rng(seed(f'ri|{mid}|{drug}'));ris=[]
   for _ in range(2000):
    cb=rng.choice(c,len(c),replace=True);vb=rng.choice(v,len(v),replace=True);tb=rng.choice(tr,len(tr),replace=True);dd=abs(vb.mean()-cb.mean())
    if dd>1e-12:ris.append(1-abs(tb.mean()-cb.mean())/dd)
   rlo,rhi=ci(ris);o=orig[(orig.module_id==mid)&(orig.drug==drug)].iloc[0];nes=o.treatment_enrichment_oriented_NES;fd=o.treatment_enrichment_fdr;fr=o.core_gene_reversal_fraction
   failed=[]
   for check,ok in [('negative_treatment_score',td<0),('treatment_g<=-0.50',tg<=-.5),('g_upper<0',ghi<0),('negative_NES',nes<0),('FDR<=0.25',fd<=.25),('counter_fraction>=0.55',fr>=.55),('RI>=0.30',ri>=.30),('RI_lower>0',rlo>0)]:
    if not ok:failed.append(check)
   cl='MODEL_NOT_CONSERVED' if not gate else 'REVERSED' if not failed else 'DISCORDANT' if td>0 and tg>=.5 and glo>0 and nes>0 and fd<=.25 and ri<=-.25 else 'PERSISTENT'
   treat.append(dict(module_id=mid,drug=drug,scenario=scenario,disease_difference=diff,disease_g=dg,disease_gate=gate,treatment_difference=td,treatment_g=tg,treatment_g_low=glo,treatment_g_high=ghi,NES=nes,FDR=fd,counter_fraction=fr,RI=ri,RI_low=rlo,RI_high=rhi,classification=cl,original_classification=o.treatment_classification,failed_reversal_checks=';'.join(failed),failed_disease_checks=';'.join(reasons),score_difference_from_original=td-o.treatment_score_difference_oriented,RI_difference_from_original=ri-o.restoration_index))
dp=pd.DataFrame(disease);contexts=[]
for row in disease:
 r=base.loc[row['module_id']].to_dict();r['g']=-row['disease_g'];r['oriented_g']=row['disease_g'];cl,sc,hf,pf,n=decide(r)
 contexts.append(dict(module_id=row['module_id'],scenario=row['scenario'],fidelity_class_with_common_score_component=cl,composite=sc,original_class=base.loc[row['module_id'],'classification'],failed_High=hf,failed_Partial=pf,disease_gate=row['disease_gate']))
wr(pd.DataFrame(contexts),'fidelity_using_unified_score_component.tsv')
wr(pd.DataFrame(audit),'animal_gene_reference_identity.tsv');wr(pd.DataFrame(scores),'unified_animal_scores.tsv');wr(dp,'disease_gate_comparison.tsv');wr(pd.DataFrame(treat),'treatment_unified_reference.tsv')
# Uncertainty summaries use independent animals, not genes as biological replicates.
intervals=[]
for row in disease:
 mid=row['module_id'];scenario=row['scenario'];gs=sorted(genes[genes.module_id.eq(mid)].mouse_gene_symbol.unique());sign=1 if mods.loc[mid,'direction']=='UP' else -1
 if scenario=='phase2_native_16':
  sc=score(e16.loc[gs].to_numpy(),np.ones(16,bool),sign);g16=mt2.set_index('sample_id').loc[e16.columns].group.to_numpy();aa=sc[g16=='HFPEF'];bb=sc[g16=='CONTROL']
 else:
  sc=score(e38.loc[gs].to_numpy(),ref38 if scenario=='phase3_original_38' else ref16,sign);aa=sc[groups=='HFPEF_VEHICLE'];bb=sc[groups=='CONTROL']
 rng=np.random.default_rng(seed('disease_interval|'+mid+'|'+scenario));xa=rng.choice(aa,(2000,len(aa)),replace=True);xb=rng.choice(bb,(2000,len(bb)),replace=True);lo,hi=ci(xa.mean(1)-xb.mean(1));gl,gh=bootstrap_g(aa,bb,'disease_g|'+mid+'|'+scenario);intervals.append(dict(module_id=mid,scenario=scenario,difference=row['disease_difference'],difference_low=lo,difference_high=hi,g=row['disease_g'],g_low=gl,g_high=gh,bootstrap_resamples=2000))
wr(pd.DataFrame(intervals),'disease_effect_intervals.tsv')
print(pd.DataFrame(disease).to_string(index=False));print(pd.DataFrame(treat).groupby(['scenario','classification']).size())
