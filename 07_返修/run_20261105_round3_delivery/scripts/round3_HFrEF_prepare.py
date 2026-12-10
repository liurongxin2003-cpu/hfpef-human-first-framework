from pathlib import Path
import pandas as pd,shutil
root=Path(__file__).resolve().parents[3];o=root/'07_返修/run_20261105_round3_delivery/04_literature_specificity';src=o/'Hahn2020_Data'
meta=pd.read_csv(o/'ClinicalCharacteristicsRNAseqSamples.csv');meta=meta[(meta['Tissue Abbr']=='RVS')&meta['Disease Abbr'].isin(['Normal','HFrEF'])].copy()
meta=meta.rename(columns={'SequenceRunId':'sample_id','Disease Abbr':'disease','Age':'age','Sex':'sex'});meta.sample_id=meta.sample_id.astype(str)
assert len(meta)==54 and meta.disease.value_counts().to_dict()=={'HFrEF':30,'Normal':24} and meta.sample_id.nunique()==54
d=pd.read_excel(src/'RawReads_RVS_Ensembl_geneName.xlsx');d=d.rename(columns={d.columns[0]:'gene_id'});d.columns=d.columns.astype(str)
d=d[['gene_id']+meta.sample_id.tolist()];assert not d.gene_id.duplicated().any() and d.iloc[:,1:].notna().all().all()
d.to_csv(o/'HFrEF_RVS_counts.tsv.gz',sep='\t',index=False,compression='gzip');meta.to_csv(o/'HFrEF_RVS_metadata.tsv',sep='\t',index=False)
print('Prepared public HFrEF specificity context: 30 HFrEF +24 control RVS; no HFpEF samples used. Controls overlap the discovery biobank, so this is not independent HFpEF validation.')
