from pathlib import Path
import pandas as pd,json,hashlib
from lxml import etree as E
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';rows=[]
for project,reference in [('PRJEB62450','aortic stenosis surgical referent'),('PRJNA879763','CAD surgical referent')]:
 dt=pd.read_csv(D/(project+'_runs.tsv'),sep='\t').fillna('');dt=dt[dt.library_strategy.eq('RNA-Seq')]
 for _,r in dt.iterrows():
  x=E.parse(str(D/(r.sample_accession+'.xml')));attributes={a.findtext('TAG'):a.findtext('VALUE') for a in x.findall('.//SAMPLE_ATTRIBUTE')}
  description=x.findtext('.//DESCRIPTION') or '';disease=attributes.get('disease','')
  case=disease=='HFpEF' if project=='PRJNA879763' else '(HFpEF)' in description
  if project=='PRJEB62450':assert ('(HFpEF)' in description) or ('Control' in r.sample_title),(r.sample_title,description)
  if project=='PRJNA879763':assert disease in ['HFpEF','non-failing']
  rows.append(dict(cohort=project,run_accession=r.run_accession,sample_accession=r.sample_accession,sample_title=r.sample_title,group='HFpEF' if case else 'surgical_reference',reference_type=reference,age=attributes.get('age','NA'),sex=attributes.get('sex','NA'),tissue=attributes.get('tissue',attributes.get('tissue_type','NA')),description=description,original_disease_field=disease or 'NA',layout=r.library_layout,read_count=r.read_count,base_count=r.base_count,fastq_bytes=sum(int(v) for v in str(r.fastq_bytes).split(';')),sample_xml_sha256=hashlib.sha256((D/(r.sample_accession+'.xml')).read_bytes()).hexdigest()))
out=pd.DataFrame(rows);out.to_csv(O/'02_validation/independent_sample_manifest.tsv',sep='\t',index=False)
mods=pd.read_csv(O/'00_inputs/HFpEF_projection_modules_v1.tsv',sep='\t');mods=mods[mods.module_status.eq('PROJECTION_READY')];assert len(mods)==26
mods.to_csv(O/'02_validation/frozen_26_modules.tsv',sep='\t',index=False)
print(out.groupby(['cohort','group']).size().to_string());print(out.groupby('cohort').fastq_bytes.sum().to_string())
