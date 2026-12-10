from pathlib import Path
import h5py,numpy as np,pandas as pd,json
O=Path(__file__).resolve().parents[1];R=O.parents[1]/'06_研究资料'
with h5py.File(R/'data/processed/SCP3342/HFpEF_snRNAseq_single_cell_portal_10.14.2025.h5ad','r') as h:
 ob=h['obs'];fields=list(ob)
 def arr(k):
  x=ob[k]
  if isinstance(x,h5py.Group):
   ca=x['categories'][:];co=x['codes'][:];return ca.astype('U')[co] if ca.dtype.kind in ['O','S','U'] else ca[co]
  a=x[:];return a.astype('U') if a.dtype.kind in ['O','S','U'] else a
 d=pd.DataFrame({k:arr(k) for k in ['donor_id','original_cell_type','percent_mito','ncount','ngenes']})
 d['donor_id']=d.donor_id.astype(str)
 d=d.groupby(['donor_id','original_cell_type']).agg(median_mito=('percent_mito','median'),median_ncount=('ncount','median'),median_ngenes=('ngenes','median')).reset_index()
 d.to_csv(O/'source_data/human_extraQC.tsv',sep='\t',index=False)
 (O/'logs/human_metadata_available.json').write_text(json.dumps({'obs_fields':fields,'age_field_available':any('age' in k.lower() for k in fields),'extra_qc_aggregation':'per donor x original cell type median; raw deposited metadata'},indent=2))
# Derive a separate reproducible mito-covariate run from the shared exact fitting implementation.
text=(O/'scripts/compute.R').read_text(encoding='utf-8-sig');prefix=text.split('for(ds in datasets){')[0]
human=text[text.index("hm<-read('metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv')"):]
human=human.replace("qrows<-list()","qrows<-list(); extra<-fread('source_data/human_extraQC.tsv'); extra[,donor_id:=as.character(donor_id)];hm[,donor_id:=as.character(donor_id)];hm<-merge(hm,extra,by=c('donor_id','original_cell_type'),sort=FALSE)")
human=human.replace("c('baseline','library_size','expressed_genes','nuclei_number','QC_PC1')","c('median_mito')")
human=human.replace("scale(log1p(meta[[q]]))","scale(meta[[q]])")
human=human.replace('human_QC_sensitivity.tsv','human_mito_sensitivity.tsv').replace('human_QC_covariates.tsv','human_mito_covariates.tsv').replace('R_session.txt','R_mito_session.txt')
(O/'scripts/mito.R').write_text(prefix+human,encoding='utf-8')
# Conditional module-score effect for the marker-adjusted comparison: remove only
# the nuisance-PC fitted contribution, keeping the fitted disease contribution.
prefix=prefix.replace('sc<-colMeans(z)','sc<-colMeans(z); if(!is.null(fit$adjustment)){cf<-lm.fit(cbind(1,labels,fit$adjustment),sc)$coefficients;sc<-sc-fit$adjustment*cf[3]}')
comp="""
for(ds in datasets){
 meta<-manifest[dataset==ds & phase2_included==TRUE];setorder(meta,group,sample_id);cols<-meta$matrix_column
 dt<-read(paste0('results/phase2/preflight/counts_formal_contrasts/',ds,'_formal_counts.tsv.gz'));ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$mouse_gene_symbol
 labels<-as.integer(meta$group=='HFPEF');mk<-fread(file.path('source_data',paste0(ds,'_marker_scores.tsv')));pc<-mk$composition_PC1[match(meta$sample_id,mk$sample_id)]
 ff<-fitcounts(ct,model.matrix(~labels+pc));ff$adjustment<-pc;out<-evaluate(ff,ds,labels,0);out[,analysis:='composition_PC1_gene_and_score_adjusted'];write(out,paste0(ds,'_composition_residual_adjusted.tsv'))
}
"""
(O/'scripts/composition.R').write_text(prefix+comp,encoding='utf-8')
