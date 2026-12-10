Sys.setlocale('LC_ALL','English_United States.utf8')
.libPaths(c('r_lib',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma);library(fgsea)})
root <- '../../../06_研究资料' # overridden below relative to run directory
root <- '../../06_研究资料'
dir.create('source_data',showWarnings=FALSE)
read <- function(p) fread(file.path(root,p),header=TRUE)
write <- function(x,p) fwrite(x,file.path('source_data',p),sep='\t')
mods <- read('metadata/HFpEF_projection_modules_v1.tsv')[module_status=='PROJECTION_READY']
covs <- read('metadata/HFpEF_module_ortholog_coverage_v1.tsv')
orth <- read('metadata/HFpEF_human_mouse_ortholog_map_v1.tsv')[one_to_one_status==TRUE]
orth[,mouse_gene_symbol:=mouse_gene_symbols]
human <- lapply(unique(mods$cell_type),function(ct) read(paste0('results/phase1/differential/',ct,'_genome_wide_limma_voom.tsv.gz')))
names(human)<-unique(mods$cell_type)
splitg <- function(s) if(is.na(s)||s=='') character() else strsplit(s,';',fixed=TRUE)[[1]]
seed <- function(s) as.integer(10000+sum(utf8ToInt(s))%%900000)
fitcounts <- function(counts,design){
 y<-DGEList(counts); keep<-filterByExpr(y,design=design); y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE]);v<-voom(y,design,plot=FALSE);f<-eBayes(lmFit(v,design),robust=TRUE)
 list(E=v$E,fc=f$coefficients[,2],t=f$t[,2],f=f)
}
classify <- function(r){
 if(r$coverage_status!='ORTHOLOG_PASS'||r$n_pairs<10||any(!is.finite(c(r$NES,r$rho,r$cosine,r$g)))) return('NOT_EVALUABLE')
 if(r$direction==1&&r$sign>=.60&&r$rho>=.20&&r$cosine>=.20&&r$padj<=.10&&r$composite>=.70)return('HIGH_FIDELITY')
 checks<-sum(c(r$sign>=.55,r$rho>=0,r$cosine>=0,r$oriented_g>0,r$padj<=.25))
 if(r$direction==1&&r$composite>=.50&&checks>=3)return('PARTIAL_FIDELITY')
 'DISCORDANT'
}
evaluate <- function(fit,ds,labels,tag){
 cv<-covs[dataset==ds & module_projection_tier=='PRIMARY'];paths<-lapply(cv$platform_measured_core_genes_mouse,splitg);names(paths)<-cv$module_id
 ranks<-sort(fit$t[is.finite(fit$t)],decreasing=TRUE);set.seed(seed(paste(ds,'PRIMARY','fgsea',sep='|'))+tag)
 fg<-suppressWarnings(as.data.table(fgseaMultilevel(paths,ranks,minSize=10,maxSize=1000,eps=0,nproc=1)))
 out<-lapply(seq_len(nrow(mods)),function(i){
  m<-mods[i]; c<-cv[module_id==m$module_id]; mm<-orth[human_gene_symbol%in%splitg(m$core_genes)];hh<-human[[m$cell_type]][filter_pass==TRUE];pp<-merge(mm,hh,by.x='human_gene_symbol',by.y='gene_symbol');pp<-pp[mouse_gene_symbol%in%names(fit$fc)]
  x<-pp$log2FC;y<-fit$fc[pp$mouse_gene_symbol];d<-if(m$direction=='UP')1 else -1;n<-length(x)
  rh<-if(n>=10)suppressWarnings(cor(x,y,method='spearman')) else NA_real_;co<-sum(x*y)/sqrt(sum(x*x)*sum(y*y));sg<-mean(sign(y)==d)
  gs<-intersect(mm$mouse_gene_symbol,rownames(fit$E));z<-fit$E[gs,,drop=FALSE];z<-z[apply(z,1,sd)>0,,drop=FALSE];z<-t(scale(t(z)));sc<-colMeans(z)
  a<-sc[labels==1];b<-sc[labels==0];pv<-((length(a)-1)*var(a)+(length(b)-1)*var(b))/(length(sc)-2);g<-(1-3/(4*length(sc)-9))*(mean(a)-mean(b))/sqrt(pv)
  en<-fg[pathway==m$module_id];nes<-if(nrow(en))en$NES else NA_real_;padj<-if(nrow(en))en$padj else NA_real_;dc<-as.numeric(sign(nes)==d)
  comp<-mean(c(dc,sg,pmax(0,pmin(1,(rh+1)/2)),pmax(0,pmin(1,(co+1)/2)),min(abs(nes)/2,1),if(is.finite(g)&&d*g>0)min(abs(g)/.8,1) else 0))
  r<-data.table(dataset=ds,iteration=tag,module_id=m$module_id,coverage_status=c$coverage_status,n_pairs=n,NES=nes,padj=padj,sign=sg,rho=rh,cosine=co,g=g,oriented_g=d*g,direction=dc,composite=comp)
  r[,classification:=classify(r)];r
 });rbindlist(out)
}
manifest<-read('metadata/HFpEF_mouse_sample_manifest_v1.tsv')
datasets<-c('GSE245034','GSE249409','GSE236584');B<-199L
markers<-list(CM=c('Tnnt2','Ryr2','Myh6','Myh7','Ttn','Actc1'),FB=c('Col1a1','Col1a2','Col3a1','Dcn','Lum','Pdgfra'),EC=c('Pecam1','Cdh5','Emcn','Kdr','Klf2'),PC=c('Rgs5','Pdgfrb','Cspg4','Des','Abcc9'),MY=c('Ptprc','Lyz2','C1qa','C1qb','C1qc','Adgre1'),LY=c('Cd3d','Cd3e','Nkg7','Cd79a','Ms4a1'))
allcore<-unique(unlist(lapply(read('metadata/HFpEF_projection_modules_v1.tsv')$core_genes,splitg)));excluded<-orth[human_gene_symbol%in%allcore,mouse_gene_symbol]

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
