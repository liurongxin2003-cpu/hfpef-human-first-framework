"""Small exploratory age and age/sex models from recovered original Table S1.
Primary all-sample Welch analysis is never replaced or selected by these results.
"""
from pathlib import Path
import pandas as pd,numpy as np,json
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
O=Path(__file__).resolve().parents[1];D=O/'02_validation';meta=pd.read_csv(D/'independent_sample_manifest.tsv',sep='\t');meta=meta[meta.cohort.eq('PRJEB62450')].set_index('run_accession');V=pd.read_csv(D/'Inacio_all26_module_validation.tsv',sep='\t');scores=pd.read_csv(D/'Inacio_module_sample_scores.tsv',sep='\t');rows=[]
assert len(meta)==10 and meta.age.notna().all() and meta.sex.isin(['female','male']).all()
for model in ['age','age_sex']:
 X=pd.DataFrame({'intercept':1.,'disease':meta.group.eq('HFpEF').astype(float),'age_centered':meta.age-meta.age.mean()},index=meta.index)
 if model=='age_sex':X['female']=meta.sex.eq('female').astype(float)
 assert np.linalg.matrix_rank(X)==X.shape[1];assert len(X)-X.shape[1] in [6,7]
 for r in V.itertuples():
  row=dict(module_id=r.module_id,model=model,n=10,residual_df=len(X)-X.shape[1],primary_effect=r.effect,primary_BH_q=r.BH_q,coverage=r.coverage,scored_genes=r.scored_genes)
  if r.status!='EVALUABLE':row.update(status='NOT_EVALUABLE',reason=r.reason);rows.append(row);continue
  y=scores[scores.module_id.eq(r.module_id)].set_index('run_accession').oriented_module_score.loc[X.index];fit=sm.OLS(y,X).fit();ci=fit.conf_int().loc['disease']
  row.update(status='EVALUABLE',reason='',effect=fit.params.disease,ci_low=ci.iloc[0],ci_high=ci.iloc[1],p=fit.pvalues.disease,discovery_direction_concordant=bool(fit.params.disease>0),primary_direction_retained=bool((fit.params.disease>0)==(r.effect>0)),design_condition_number=np.linalg.cond(X));rows.append(row)
out=pd.DataFrame(rows);out['BH_q']=np.nan
for model in ['age','age_sex']:
 q=out.model.eq(model)&out.status.eq('EVALUABLE');out.loc[q,'BH_q']=multipletests(out.loc[q,'p'],method='fdr_bh')[1]
out.to_csv(D/'Inacio_clinical_sensitivity.tsv',sep='\t',index=False,na_rep='NA');summary=[]
for model,g in out.groupby('model',sort=False):
 q=g[g.status.eq('EVALUABLE')];summary.append(dict(model=model,evaluable=len(q),discovery_direction_concordant=int(q.discovery_direction_concordant.astype(bool).sum()),primary_direction_retained=int(q.primary_direction_retained.astype(bool).sum()),BH_significant=int((q.BH_q<.05).sum()),residual_df=int(q.residual_df.iloc[0])))
(D/'Inacio_clinical_sensitivity_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
