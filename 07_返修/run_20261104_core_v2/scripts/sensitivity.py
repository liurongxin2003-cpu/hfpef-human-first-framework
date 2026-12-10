from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
from common import decide,consensus,CLASSES
O=Path(__file__).resolve().parents[1];V1=O.parent/'run_20261104_core_v1';D=O/'03_score_sensitivity'
base=pd.concat([pd.read_csv(V1/f'source_data/{d}_observed.tsv',sep='\t') for d in ['GSE245034','GSE249409','GSE236584']],ignore_index=True)
flip=pd.read_csv(O/'01_group_identity/GSM_treatment_via_description_fidelity.tsv',sep='\t');flipped=pd.concat([base[base.dataset!='GSE236584'],flip],ignore_index=True)
scenarios=[dict(name='original',hs=.70,ps=.50,sg=.60,rc=.20,fd=.10,checks=3,w=np.ones(6)/6)]
for vals in itertools.product([.65,.70,.75],[.45,.50,.55],[.55,.60,.65],[.10,.20,.30],[.05,.10,.15]):
 if vals==(.70,.50,.60,.20,.10):continue
 hs,ps,sg,rc,fd=vals;scenarios.append(dict(name=f'grid_{len(scenarios):03d}',hs=hs,ps=ps,sg=sg,rc=rc,fd=fd,checks=3,w=np.ones(6)/6))
for name,w in [('correlation_heavy',[.10,.15,.25,.25,.15,.10]),('sample_heavy',[.15,.15,.15,.15,.15,.25]),('less_enrichment',[.18,.18,.18,.18,.10,.18])]:scenarios.append(dict(scenarios[0],name=name,w=np.array(w)))
for i,n in enumerate(['direction','sign','rank','cosine','enrichment','sample']):
 w=np.ones(6)/5;w[i]=0;scenarios.append(dict(scenarios[0],name='leave_out_'+n,w=w))
scenarios.append(dict(scenarios[0],name='partial_four_checks',checks=4))
rows=[];summ=[];cons=[]
for identity,frame in [('matrix_prefix_original',base),('GSM_treatment_via_description',flipped)]:
 for sc in scenarios:
  records=[]
  for r in frame.to_dict('records'):
   cl,score,hf,pf,n=decide(r,**{k:v for k,v in sc.items() if k!='name'});r.update(identity=identity,scenario=sc['name'],classification=cl,composite_sensitivity=score,high_failed_checks=hf,partial_failed_checks=pf,weak_checks_passed=n);records.append(r)
  a=pd.DataFrame(records);c=consensus(a);c['identity']=identity;c['scenario']=sc['name'];cons.append(c);rows.extend(records)
  counts=a.classification.value_counts();summ.append(dict(identity=identity,scenario=sc['name'],**{cl:int(counts.get(cl,0)) for cl in CLASSES},SUPPORTED=int(a.classification.isin(CLASSES[:2]).sum()),CONSENSUS=int(c.consensus.eq('PAN_MODEL_CONSERVED').sum())))
results=pd.DataFrame(rows);results.to_csv(D/'all_module_scenario_classifications.tsv',sep='\t',index=False);pd.DataFrame(summ).to_csv(D/'scenario_counts.tsv',sep='\t',index=False);pd.concat(cons,ignore_index=True).to_csv(D/'scenario_consensus.tsv',sep='\t',index=False)
pd.DataFrame([{**{k:v for k,v in s.items() if k!='w'},'weights_direction_sign_rank_cosine_enrichment_sample':';'.join(map(str,s['w']))} for s in scenarios]).to_csv(D/'scenario_parameters.tsv',sep='\t',index=False)
baseline=results[(results.scenario=='original')&(results.identity=='matrix_prefix_original')];assert (baseline.classification.to_numpy()==base.classification.to_numpy()).all();baseline.to_csv(D/'original_module_evidence_and_failures.tsv',sep='\t',index=False)
highs=base[base.classification=='HIGH_FIDELITY'][['module_id','dataset']];stab=[]
for identity in results.identity.unique():
 for r in highs.itertuples(index=False):
  g=results[(results.identity==identity)&(results.module_id==r.module_id)&(results.dataset==r.dataset)];stab.append(dict(identity=identity,module_id=r.module_id,dataset=r.dataset,n_scenarios=len(g),high_count=int(g.classification.eq('HIGH_FIDELITY').sum()),high_fraction=float(g.classification.eq('HIGH_FIDELITY').mean()),supported_count=int(g.classification.isin(CLASSES[:2]).sum()),high_lost_scenarios=';'.join(g.loc[g.classification!='HIGH_FIDELITY','scenario'])))
pd.DataFrame(stab).to_csv(D/'original_High_stability.tsv',sep='\t',index=False)
# Explicit 2-model exclusion sensitivity, no re-use of the three-model PAN label.
tw=base[base.dataset!='GSE236584'];cc=consensus(tw);cc['consensus']=cc.consensus.replace({'PAN_MODEL_CONSERVED':'SUPPORTED_BOTH_SAME_STUDY_DATASETS'});cc.to_csv(O/'01_group_identity/two_model_exclusion_consensus.tsv',sep='\t',index=False)
for identity,f in [('matrix_prefix_original',base),('GSM_treatment_via_description',flipped)]:consensus(f).to_csv(O/f'01_group_identity/{identity}_consensus.tsv',sep='\t',index=False)
# Source-paper S6 panel A external genes, complete list rather than selected subset.
R=O.parents[1]/'06_研究资料';raw=pd.read_csv(R/'data/processed/phase2_mouse/GSE236584_HFpEF_CON_bulk_RNA-seq.txt.gz',sep='\t');c=[x for x in raw.columns if x.startswith('FPKM')];genes=['Vwf','Cdh5','Pecam1','Gata2','Egfr','Id1','Id3','Sox18','Kdr','Egfl7'];rs=[]
for g in genes:
 row=raw[raw.symbol.eq(g)];cv=[x for x in c if 'con-' in x];hv=[x for x in c if 'HF-' in x];a=row[cv].to_numpy().mean();b=row[hv].to_numpy().mean();rs.append(dict(source='Published Supplementary Figure S6A',gene=g,matrix_con_mean_FPKM=a,matrix_HF_mean_FPKM=b,prefix_HFpEF_minus_control=b-a,treatment_description_HFpEF_minus_control=a-b,paper_plotted_HFpEF_direction='DOWN',prefix_direction_matches_S6=bool(b<a),note='Direction concordance with the published figure cannot identify whether GSM title/treatment or description is erroneous'))
pd.DataFrame(rs).to_csv(O/'01_group_identity/published_S6A_direction_crosscheck.tsv',sep='\t',index=False)
print('scenarios',len(scenarios));print(pd.DataFrame(stab)[['identity','module_id','dataset','n_scenarios','high_count','supported_count']].to_string(index=False))
