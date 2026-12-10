Sys.setlocale('LC_ALL','English_United States.utf8')
suppressPackageStartupMessages({library(data.table);library(edgeR)})
root<-Sys.getenv('HFPEF_ROOT', unset='.');R<-file.path(root,'06_研究资料');O<-file.path(root,'07_返修/run_20261105_round3_delivery')
ms<-readRDS(file.path(tools::R_user_dir('msigdbr','cache'),'msigdb.2026.1.Hs.C2.rds'));genes<-unique(ms$db_gene_symbol[ms$gs_name=='REACTOME_VESICLE_MEDIATED_TRANSPORT']);stopifnot(length(genes)==729)
cached<-readRDS(file.path(R,'results/phase1/phase1_analysis_objects.rds'))$fits$Macrophage
meta<-copy(cached$meta);dt<-fread(file.path(R,'results/phase1/pseudobulk/Macrophage_pseudobulk_counts.tsv.gz'),header=TRUE);cols<-as.character(meta$donor_id);counts<-as.matrix(dt[,..cols]);rownames(counts)<-dt$gene_symbol
old<-fread(file.path(R,'results/phase1/loo/Macrophage_LOO_raw_cache.tsv.gz'))[gs_name=='REACTOME_VESICLE_MEDIATED_TRANSPORT']
out<-list()
for(d in old$omitted_donor){
 take<-as.character(meta$donor_id)!=as.character(d);m<-droplevels(as.data.frame(meta[take]));de<-model.matrix(~original_disease+sex+biosample_id,m)
 keep<-filterByExpr(DGEList(counts[,take,drop=FALSE]),design=de);n<-sum(genes %in% rownames(counts)[keep])
 out[[length(out)+1]]<-data.table(omitted_donor=d,donor_present=d %in% meta$donor_id,measured_pathway_genes=n,pathway_size=729,coverage=n/729,fgsea_size_eligible=n>=15&&n<=500,original_NES_missing=is.na(old[omitted_donor==d]$loo_NES),reason=if(n>500)'Above frozen fgsea maxSize500' else if(n<15)'Below frozen fgsea minSize15' else 'Size eligible')
}
d<-rbindlist(out);fwrite(d,file.path(O,'05_supplementary/LOO_pathway_size_explanation.tsv'),sep='\t');print(d[original_NES_missing==TRUE]);print(table(d$fgsea_size_eligible,d$original_NES_missing))
