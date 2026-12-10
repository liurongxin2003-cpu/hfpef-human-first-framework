Sys.setlocale('LC_ALL','English_United States.utf8')
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
root<-Sys.getenv('HFPEF_ROOT', unset='.');R<-file.path(root,'06_研究资料');O<-file.path(root,'07_返修/run_20261105_round3_delivery');D<-file.path(O,'04_literature_specificity')
meta<-fread(file.path(D,'HFrEF_RVS_metadata.tsv'));meta[,case:=as.numeric(disease=='HFrEF')];meta[,sex:=factor(tolower(sex))]
dt<-fread(file.path(D,'HFrEF_RVS_counts.tsv.gz'),header=TRUE);cols<-as.character(meta$sample_id);counts<-as.matrix(dt[,..cols]);rownames(counts)<-dt$gene_id
design<-model.matrix(~case+age+sex,meta);stopifnot(qr(design)$rank==ncol(design));y<-DGEList(counts);keep<-filterByExpr(y,design=design);y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);v<-voom(y,design,plot=FALSE)
ann<-fread(file.path(R,'results/phase1/pseudobulk/SCP3342_gene_annotation.tsv.gz'));ann<-ann[!duplicated(gene_symbol) & !duplicated(gene_symbol,fromLast=TRUE)];ann[,gene_id:=sub('\\..*','',gene_id)]
mods<-fread(file.path(R,'metadata/HFpEF_projection_modules_v1.tsv'))[module_status=='PROJECTION_READY'];out<-list();scores<-list()
for(i in seq_len(nrow(mods))){
 m<-mods[i];core<-strsplit(m$core_genes,';',fixed=TRUE)[[1]];ids<-ann[gene_symbol %in% core & gene_id %in% rownames(v$E)]$gene_id;ee<-v$E[ids,,drop=FALSE];ee<-ee[apply(ee,1,sd)>0,,drop=FALSE]
 n<-nrow(ee);pass<-n>=15 && n/length(core)>=.6
 if(pass){
  s<-colMeans(t(scale(t(ee))))*ifelse(m$direction=='DOWN',-1,1);dd<-data.frame(score=s,meta);f<-lm(score~case+age+sex,dd);cf<-summary(f)$coefficients['case',];ci<-confint(f,'case')
  result<-data.table(module_id=m$module_id,human_cell_provenance=m$cell_type,human_direction=m$direction,core_genes=length(core),scored_genes=n,coverage=n/length(core),evaluable=TRUE,effect=cf[1],ci_low=ci[1],ci_high=ci[2],p=cf[4],n=54,residual_df=df.residual(f))
  scores[[length(scores)+1]]<-data.table(module_id=m$module_id,sample_id=meta$sample_id,disease=meta$disease,age=meta$age,sex=meta$sex,score=s)
 }else result<-data.table(module_id=m$module_id,human_cell_provenance=m$cell_type,human_direction=m$direction,core_genes=length(core),scored_genes=n,coverage=n/length(core),evaluable=FALSE,effect=NA_real_,ci_low=NA_real_,ci_high=NA_real_,p=NA_real_,n=54,residual_df=NA_real_)
 out[[i]]<-result
}
d<-rbindlist(out);d[,BH_q:=p.adjust(p,method='BH')];fwrite(d,file.path(D,'HFrEF_fixed_module_context.tsv'),sep='\t',na='NA');fwrite(rbindlist(scores),file.path(D,'HFrEF_fixed_module_sample_scores.tsv'),sep='\t')

print(d[,.(total=.N,evaluable=sum(evaluable),positive=sum(effect>0,na.rm=TRUE),concordant_q05=sum(effect>0 & BH_q<.05,na.rm=TRUE))]);print(d[module_id %in% c('HFPM_CM_DOWN_014','HFPM_EC1_DOWN_008','HFPM_FB_DOWN_001','HFPM_FB_DOWN_003','HFPM_MAC_DOWN_001')])
