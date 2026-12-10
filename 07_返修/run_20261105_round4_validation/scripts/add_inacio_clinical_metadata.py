"""Transcribe verified source Table S1, preserving initial ENA-only metadata."""
from pathlib import Path
import pandas as pd,hashlib,shutil,json
O=Path(__file__).resolve().parents[1];D=O/'02_validation';p=D/'independent_sample_manifest.tsv';prior=D/'independent_sample_manifest_ENA_only.tsv'
if not prior.exists():shutil.copy2(p,prior)
meta=pd.read_csv(prior,sep='\t');pdf=O/'01_candidates/Inacio_EuropePMC_supplement/source_supplement/biomedicines-2498725-supplementary.pdf'
rows=[['NET_101', 'HFpEF', 80, 'female'], ['NET_103', 'HFpEF', 65, 'male'], ['NET_107', 'HFpEF', 68, 'male'], ['NET_112', 'HFpEF', 78, 'female'], ['NET_113', 'HFpEF', 74, 'female'], ['NET_114', 'HFpEF', 78, 'male'], ['Ctrl_3', 'AS', 58, 'female'], ['Ctrl_4', 'AS', 50, 'female'], ['Ctrl_6', 'AS', 58, 'male'], ['Ctrl_7', 'AS', 79, 'male']]
clinical=pd.DataFrame(rows,columns=['source_patient','source_group','age','sex']);clinical['sample_title']=clinical.source_patient.str.replace('Ctrl_','Control_',regex=False);clinical['source']='Inacio2023 original supplementary Table S1';clinical['source_pdf_sha256']=hashlib.sha256(pdf.read_bytes()).hexdigest();clinical.to_csv(D/'Inacio_TableS1_clinical_metadata.tsv',sep='\t',index=False)
for r in clinical.itertuples():
 q=meta.cohort.eq('PRJEB62450')&meta.sample_title.eq(r.sample_title);assert q.sum()==1
 assert meta.loc[q,'group'].iloc[0]==('HFpEF' if r.source_group=='HFpEF' else 'surgical_reference')
 for k in ['age','sex']:meta.loc[q,k]=getattr(r,k)
 meta.loc[q,'clinical_metadata_source']=r.source
meta.to_csv(p,sep='\t',index=False,na_rep='NA')
lock=D/'ANALYSIS_LOCK.md';t=lock.read_text(encoding='utf8');amend='''

## Metadata amendment before disease-effect inspection
2026-11-05 12:37 Asia/Shanghai. The original supplementary PDF was recovered via Europe PMC supplementaryFiles after primary download endpoints failed. Visual inspection of source Table S1 established individual age and sex for all ten Inacio donors, including an explicit Ctrl_3/4/6/7 to ENA Control_3/4/6/7 alias crosswalk. Prior ENA-only metadata are preserved. Group fields agree independently with ENA descriptions. No cohort module disease effects have yet been computed or inspected; six complete sample quantifications existed at this point.

The fixed Welch primary comparison and all 26 cores/coverage rules remain unchanged. Add exploratory age-only OLS (intercept+disease+centered age, residual df7) and age+sex OLS (df6), with separate BH across estimable modules within each model. Do not choose between these models by P value, add disease interactions or fit BMI/comorbidity terms in n10. Report all directions, intervals, P and q including NA; this amendment is a newly added sensitivity, not a prospectively specified original endpoint. RIN and other unreported sample-level technical metadata remain unavailable.
'''
if '## Metadata amendment before disease-effect inspection' not in t:lock.write_text(t+amend,encoding='utf8')
(O/'qa/Inacio_S1_crosswalk.json').write_text(json.dumps(dict(source_pdf=str(pdf),sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),visually_verified=True,rows=10,HFpEF_female=3,HFpEF_male=3,AS_female=2,AS_male=2),indent=2));print(meta[meta.cohort.eq('PRJEB62450')][['sample_title','group','age','sex']].to_string(index=False))
