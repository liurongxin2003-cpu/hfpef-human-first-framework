Sys.setlocale('LC_ALL','English_United States.utf8');source('scripts/shared.R',encoding='UTF-8')
ds<-'GSE236584';meta<-manifest[dataset==ds & phase2_included==TRUE];setorder(meta,group,sample_id);cols<-meta$matrix_column
dt<-read(paste0('results/phase2/preflight/counts_formal_contrasts/',ds,'_formal_counts.tsv.gz'));ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$mouse_gene_symbol
for(mapping in c('matrix_prefix_original','GSM_treatment_via_description')){
 lab<-as.integer(meta$group=='HFPEF');if(mapping!='matrix_prefix_original')lab<-1L-lab
 ff<-fitcounts(ct,model.matrix(~lab));rr<-evaluate(ff,ds,lab,0);rr[,mapping:=mapping]
 fwrite(rr,paste0('01_group_identity/',mapping,'_fidelity.tsv'),sep='\t')
 fwrite(data.table(mouse_gene_symbol=names(ff$fc),log2FC=ff$fc,moderated_t=ff$t),paste0('01_group_identity/',mapping,'_gene_effects.tsv.gz'),sep='\t')
}
