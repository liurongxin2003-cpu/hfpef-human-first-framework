Sys.setlocale('LC_ALL','English_United States.utf8')
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
root<-Sys.getenv('HFPEF_ROOT', unset='.');R<-file.path(root,'06_研究资料');O<-file.path(root,'07_返修/run_20261105_round3_delivery')
cached<-readRDS(file.path(R,'results/phase1/phase1_analysis_objects.rds'));mods<-fread(file.path(R,'metadata/HFpEF_projection_modules_v1.tsv'))[module_status=='PROJECTION_READY']
baseline<-fread(file.path(O,'03_sex/fixed_module_sex_sensitivity.tsv'))[scenario=='baseline']
res<-list()
for(ct in unique(mods$cell_type)){
 meta<-copy(cached$fits[[ct]]$meta);E0<-cached$fits[[ct]]$E
 dt<-fread(file.path(O,paste0('03_sex/reconstructed_corrected_counts/',ct,'_CellBender_pseudobulk.tsv.gz')),header=TRUE);cols<-as.character(meta$donor_id);counts<-as.matrix(dt[,..cols]);rownames(counts)<-dt$gene_symbol
 design<-model.matrix(~original_disease+sex+biosample_id,meta);y<-DGEList(counts);keep<-filterByExpr(y,design=design);y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);v<-voom(y,design,plot=FALSE)
 for(i in which(mods$cell_type==ct)){
  m<-mods[i];core<-strsplit(m$core_genes,';',fixed=TRUE)[[1]];gs<-intersect(core,rownames(v$E));ee<-v$E[gs,,drop=FALSE];ee<-ee[apply(ee,1,sd)>0,,drop=FALSE]
  score<-colMeans(t(scale(t(ee))))*ifelse(m$direction=='DOWN',-1,1)
  dd<-data.frame(score,meta);fit<-lm(score~original_disease+sex+biosample_id,dd);z<-summary(fit)$coefficients['original_diseasehfpef',];ci<-confint(fit,'original_diseasehfpef')
  old<-baseline[module_id==m$module_id]
  res[[length(res)+1]]<-data.table(module_id=m$module_id,cell_type=ct,n=nrow(meta),core_genes=length(core),scored_genes=nrow(ee),effect=z[1],ci_low=ci[1],ci_high=ci[2],p=z[4],CellRanger_effect=old$effect,direction_retained=sign(z[1])==sign(old$effect),residual_df=df.residual(fit))
 }
}
d<-rbindlist(res);d[,BH_q:=p.adjust(p,method='BH')];fwrite(d,file.path(O,'03_sex/reconstructed_corrected_counts/frozen_module_CellBender_sensitivity.tsv'),sep='\t')

print(d[,.(modules=.N,direction_retained=sum(direction_retained),q_lt05=sum(BH_q<.05))])
