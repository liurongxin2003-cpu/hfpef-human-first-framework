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
for(ds in datasets){
 message('MOUSE ',ds)
 meta<-manifest[dataset==ds & phase2_included==TRUE];setorder(meta,group,sample_id)
 dt<-read(paste0('results/phase2/preflight/counts_formal_contrasts/',ds,'_formal_counts.tsv.gz'));cols<-meta$matrix_column;ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$mouse_gene_symbol
 labels<-as.integer(meta$group=='HFPEF');design<-model.matrix(~labels);base<-fitcounts(ct,design);obs<-evaluate(base,ds,labels,0);write(obs,paste0(ds,'_observed.tsv'))
 # No pairing/block is recorded in the original group-only experiment; all animals are distinct.
 set.seed(20261104+match(ds,datasets));alloc<-combn(seq_along(labels),sum(labels));original<-which(apply(alloc,2,function(x)identical(as.integer(x),which(labels==1))))
 idx<-sample(setdiff(seq_len(ncol(alloc)),original),B,replace=FALSE);perms<-alloc[,idx,drop=FALSE];write(data.table(iteration=seq_len(B),HFPEF_sample_ids=apply(perms,2,function(j)paste(meta$sample_id[j],collapse=';'))),paste0(ds,'_allocations.tsv'))
 checkpoint<-file.path('source_data',paste0(ds,'_permutations.tsv'))
 complete<-file.exists(checkpoint) && nrow(fread(checkpoint))==26*B
 if(!complete){
  for(k in seq_len(B)){
   lab<-rep(0L,length(labels));lab[perms[,k]]<-1L;ff<-fitcounts(ct,model.matrix(~lab));rr<-evaluate(ff,ds,lab,k)
   fwrite(rr,file.path('source_data',paste0(ds,'_permutations.tsv')),sep='\t',append=k>1)
   if(k%%10==0)message(ds,' permutation ',k,'/',B)
  }
 }
 # A single marker PC limits adjustment to one additional coefficient. All frozen core genes excluded.
 mz<-t(scale(t(base$E)));scores<-sapply(markers,function(g){gg<-intersect(setdiff(g,excluded),rownames(mz));if(length(gg)>=2)colMeans(mz[gg,,drop=FALSE]) else rep(NA_real_,ncol(mz))})
 usable<-colSums(is.na(scores))==0 & apply(scores,2,sd)>0;scores<-scores[,usable,drop=FALSE];pc<-prcomp(scores,center=TRUE,scale.=TRUE);composition_PC1<-as.numeric(scale(pc$x[,1]));ad<-fitcounts(ct,model.matrix(~labels+composition_PC1));adj<-evaluate(ad,ds,labels,0);adj[,analysis:='composition_PC1_adjusted'];write(adj,paste0(ds,'_composition_adjusted.tsv'));write(data.table(sample_id=meta$sample_id,group=meta$group,composition_PC1,scores),paste0(ds,'_marker_scores.tsv'))
 write(data.table(marker_group=names(markers),markers_used=sapply(markers,function(g)paste(intersect(setdiff(g,excluded),rownames(mz)),collapse=';')),PC1_fraction=sum(pc$sdev[1]^2)/sum(pc$sdev^2)),paste0(ds,'_markers_used.tsv'))
}
# Rebuild four-group bulk expression from frozen count matrix (same animals and preprocessing).
mt<-read('metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv')[phase3_included==TRUE];cols<-mt$matrix_column
dt<-read('results/phase3/preflight/GSE245034_four_group_counts.tsv.gz');ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt[[1]];group<-factor(mt$phase3_group);f<-fitcounts(ct,model.matrix(~0+group));write(data.table(gene=rownames(f$E),as.data.table(f$E)), 'bulk_fourgroup_expression.tsv.gz');write(mt,'bulk_fourgroup_metadata.tsv')
# Human module sensitivity: original sex/pool model plus ONE QC variable per fit, or QC PC1.
hm<-read('metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv')[included==TRUE];hrows<-list();qrows<-list()
for(cell in unique(mods$cell_type)){
 message('HUMAN ',cell);meta<-hm[original_cell_type==cell];meta[,donor_id:=as.character(donor_id)];dt<-read(paste0('results/phase1/pseudobulk/',cell,'_pseudobulk_counts.tsv.gz'));cols<-meta$donor_id;ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$gene_symbol
 meta[,disease:=as.integer(original_disease=='hfpef')];meta[,sex:=factor(sex)];meta[,pool:=factor(biosample_id)]
 qs<-scale(log1p(as.matrix(meta[,.(library_size,expressed_genes,nuclei_number)])));pc<-prcomp(qs);meta[,QC_PC1:=as.numeric(scale(pc$x[,1]))]
 for(q in c('baseline','library_size','expressed_genes','nuclei_number','QC_PC1')){
  de<-model.matrix(~disease+sex+pool,meta)
  if(q!='baseline'){v<-if(q=='QC_PC1')meta[[q]] else as.numeric(scale(log1p(meta[[q]])));de<-cbind(de,QC=v)}
  stopifnot(qr(de)$rank==ncol(de),nrow(de)-ncol(de)>=10)
  ff<-fitcounts(ct,de);mi<-mods[cell_type==cell];paths<-lapply(mi$core_genes,splitg);names(paths)<-mi$module_id;set.seed(20261104);fg<-suppressWarnings(as.data.table(fgseaMultilevel(paths,sort(ff$t,decreasing=TRUE),minSize=10,maxSize=1000,eps=0,nproc=1)))
  for(i in seq_len(nrow(mi))){m<-mi[i];gs<-intersect(splitg(m$core_genes),rownames(ff$E));direction<-if(m$direction=='UP')1 else -1;sc<-colMeans(t(scale(t(ff$E[gs,,drop=FALSE]))))*direction
   sf<-lm.fit(de,sc);df<-nrow(de)-ncol(de);se<-sqrt(sum(sf$residuals^2)/df*solve(crossprod(de))[2,2]);eff<-sf$coefficients[2];en<-fg[pathway==m$module_id]
   hrows[[length(hrows)+1]]<-data.table(domain='human_QC',dataset='SCP3342',cell_type=cell,module_id=m$module_id,analysis=q,n=nrow(meta),residual_df=df,n_genes=length(gs),effect=eff,ci_low=eff-qt(.975,df)*se,ci_high=eff+qt(.975,df)*se,p_value=2*pt(-abs(eff/se),df),mean_oriented_logFC=mean(ff$fc[gs])*direction,NES=en$NES*direction,enrichment_fdr=en$padj,classification=if(nrow(en)&&en$NES*direction>0)'DIRECTION_RETAINED' else 'DIRECTION_OPPOSED')
  }
 }
 qrows[[cell]]<-meta
}
write(rbindlist(hrows,fill=TRUE),'human_QC_sensitivity.tsv');write(rbindlist(qrows,fill=TRUE),'human_QC_covariates.tsv');capture.output(sessionInfo(),file='logs/R_session.txt')
message('ALL R COMPUTATION COMPLETE')

