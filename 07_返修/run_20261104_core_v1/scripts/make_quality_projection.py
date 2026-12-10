from pathlib import Path
O=Path(__file__).resolve().parents[1];p=(O/'scripts/compute.R').read_text(encoding='utf-8-sig').split('for(ds in datasets){')[0]
suffix="""
hm<-read('metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv')[included==TRUE];hm[,donor_id:=as.character(donor_id)];extra<-fread('source_data/human_extraQC.tsv');extra[,donor_id:=as.character(donor_id)];hm<-merge(hm,extra,by=c('donor_id','original_cell_type'),sort=FALSE)
for(q in c('QC_PC1','median_mito')){
 for(cell in names(human)){
  meta<-hm[original_cell_type==cell];cols<-meta$donor_id;dt<-read(paste0('results/phase1/pseudobulk/',cell,'_pseudobulk_counts.tsv.gz'));ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$gene_symbol
  disease<-as.integer(meta$original_disease=='hfpef');sex<-factor(meta$sex);pool<-factor(meta$biosample_id)
  qc<-if(q=='QC_PC1') as.numeric(scale(prcomp(scale(log1p(as.matrix(meta[,.(library_size,expressed_genes,nuclei_number)]))))$x[,1])) else as.numeric(scale(meta$median_mito))
  ff<-fitcounts(ct,model.matrix(~disease+sex+pool+qc));human[[cell]]<-data.table(gene_symbol=names(ff$fc),log2FC=ff$fc,filter_pass=TRUE);write(human[[cell]],paste0('human_',cell,'_',q,'_gene_effects.tsv'))
 }
 for(ds in datasets){
  meta<-manifest[dataset==ds & phase2_included==TRUE];setorder(meta,group,sample_id);cols<-meta$matrix_column;dt<-read(paste0('results/phase2/preflight/counts_formal_contrasts/',ds,'_formal_counts.tsv.gz'));ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$mouse_gene_symbol;labels<-as.integer(meta$group=='HFPEF');ff<-fitcounts(ct,model.matrix(~labels));z<-evaluate(ff,ds,labels,0);z[,analysis:=paste0('human_',q,'_adjusted_projection')];write(z,paste0(ds,'_human_',q,'_projection.tsv'))
 }
}
"""
(O/'scripts/human_projection.R').write_text(p+suffix,encoding='utf-8')
