import numpy as np,pandas as pd
CLASSES=['HIGH_FIDELITY','PARTIAL_FIDELITY','DISCORDANT','NOT_EVALUABLE']
def decide(r,hs=.70,ps=.50,sg=.60,rc=.20,fd=.10,checks=3,w=None):
 if w is None:w=np.ones(6)/6
 a=np.array([r['direction'],r['sign'],np.clip((r['rho']+1)/2,0,1),np.clip((r['cosine']+1)/2,0,1),min(abs(r['NES'])/2,1),min(abs(r['g'])/.8,1) if r['oriented_g']>0 else 0])
 score=float(a@w);missing=[]
 if r['coverage_status']!='ORTHOLOG_PASS':missing.append('coverage_not_ORTHOLOG_PASS')
 if r['n_pairs']<10:missing.append('paired_core_genes<10')
 if not np.isfinite([r['NES'],r['rho'],r['cosine'],r['g']]).all():missing.append('missing_required_component')
 hc={'NES_direction_agreement':r['direction']==1,f'gene_sign>={sg}':r['sign']>=sg,f'rho>={rc}':r['rho']>=rc,f'cosine>={rc}':r['cosine']>=rc,f'enrichment_FDR<={fd}':r['padj']<=fd,f'composite>={hs}':score>=hs}
 n=sum([r['sign']>=.55,r['rho']>=0,r['cosine']>=0,r['oriented_g']>0,r['padj']<=.25])
 pc={'NES_direction_agreement':r['direction']==1,f'composite>={ps}':score>=ps,f'weak_checks>={checks}':n>=checks}
 cl='NOT_EVALUABLE' if missing else 'HIGH_FIDELITY' if all(hc.values()) else 'PARTIAL_FIDELITY' if all(pc.values()) else 'DISCORDANT'
 return cl,score,';'.join(missing+[k for k,v in hc.items() if not v]),';'.join(missing+[k for k,v in pc.items() if not v]),n
def consensus(frame):
 rows=[]
 for mid,g in frame.groupby('module_id'):
  ok=g[g.classification!='NOT_EVALUABLE'];su=ok[ok.classification.isin(CLASSES[:2])];directions=np.sign(ok.NES);conflict=len(set(directions))>1
  cl='NOT_EVALUABLE' if len(ok)<2 else 'CROSS_MODEL_DISCORDANT' if conflict or len(su)==0 else 'MODEL_CLASS_CONSERVED' if set(su.dataset)=={'GSE245034','GSE236584'} else 'PAN_MODEL_CONSERVED' if len(su)>=2 and 'GSE249409' in set(su.dataset) else 'MODEL_SPECIFIC' if len(su)==1 else 'CROSS_MODEL_DISCORDANT'
  rows.append(dict(module_id=mid,consensus=cl,n_support=len(su),n_evaluable=len(ok),NES_direction_conflict=conflict))
 return pd.DataFrame(rows)
