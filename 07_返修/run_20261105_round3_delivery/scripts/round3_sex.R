Sys.setlocale('LC_ALL','English_United States.utf8')
suppressPackageStartupMessages(library(data.table))
ROOT<-Sys.getenv('HFPEF_ROOT', unset='.')
R<-file.path(ROOT,'06_研究资料');O<-file.path(ROOT,'07_返修/run_20261105_round3_delivery')
cached<-readRDS(file.path(R,'results/phase1/phase1_analysis_objects.rds'))
mods<-fread(file.path(R,'metadata/HFpEF_projection_modules_v1.tsv'))[module_status=='PROJECTION_READY']
scores<-list();results<-list();counts<-list()
for(i in seq_len(nrow(mods))){
 m<-mods[i];obj<-cached$fits[[m$cell_type]];E<-obj$E;meta<-copy(obj$meta)
 stopifnot(setequal(colnames(E),as.character(meta$donor_id)))
 meta<-meta[match(colnames(E),as.character(meta$donor_id))]
 stopifnot(identical(colnames(E),as.character(meta$donor_id)))
 gs<-intersect(strsplit(m$core_genes,';',fixed=TRUE)[[1]],rownames(E));E<-E[gs,,drop=FALSE]
 E<-E[apply(E,1,sd)>0,,drop=FALSE]
 s<-colMeans(t(scale(t(E))))*ifelse(m$direction=='DOWN',-1,1)
 d<-data.frame(score=s,case=as.numeric(meta$original_disease=='hfpef'),male=as.numeric(meta$sex=='male'),pool=droplevels(meta$biosample_id))
 scores[[i]]<-data.table(module_id=m$module_id,cell_type=m$cell_type,donor_id=meta$donor_id,sex=as.character(meta$sex),disease=as.character(meta$original_disease),pool=as.character(meta$biosample_id),score=s,n_genes=nrow(E))
 counts[[i]]<-data.table(module_id=m$module_id,cell_type=m$cell_type,control_female=sum(d$case==0 & d$male==0),control_male=sum(d$case==0 & d$male==1),hfpef_female=sum(d$case==1 & d$male==0),hfpef_male=sum(d$case==1 & d$male==1))
 for(scenario in c('baseline','interaction','female','male')){
  dd<-if(scenario=='female')d[d$male==0,,drop=FALSE] else if(scenario=='male')d[d$male==1,,drop=FALSE] else d
  dd$pool<-droplevels(dd$pool)
  formula<-if(scenario=='baseline')score~case+male+pool else if(scenario=='interaction')score~case*male+pool else score~case+pool
  X<-model.matrix(formula,dd);rank<-qr(X)$rank;df<-nrow(X)-rank
  four<-table(factor(dd$case,levels=0:1));eligible<-rank==ncol(X) && df>=6 && all(four>=4)
  if(scenario=='interaction')eligible<-eligible && min(table(d$case,d$male))>=4 && df>=10
  term<-if(scenario=='interaction')'case:male' else 'case'
  if(eligible){
   fit<-lm(formula,dd);z<-summary(fit)$coefficients[term,];ci<-confint(fit,term,level=.95)
   rr<-data.table(module_id=m$module_id,cell_type=m$cell_type,scenario,n=nrow(dd),rank,parameters=ncol(X),residual_df=df,estimable=TRUE,effect=z[1],se=z[2],ci_low=ci[1],ci_high=ci[2],p=z[4],term)
  }else rr<-data.table(module_id=m$module_id,cell_type=m$cell_type,scenario,n=nrow(dd),rank,parameters=ncol(X),residual_df=df,estimable=FALSE,effect=NA_real_,se=NA_real_,ci_low=NA_real_,ci_high=NA_real_,p=NA_real_,term)
  results[[length(results)+1]]<-rr
 }
}
tab<-rbindlist(results)
tab[,BH_q:=NA_real_]
tab[scenario=='interaction',BH_q:=p.adjust(p,method='BH')]
tab[scenario %in% c('female','male'),BH_q:=p.adjust(p,method='BH')]
fwrite(tab,file.path(O,'03_sex/fixed_module_sex_sensitivity.tsv'),sep='\t',na='NA')
fwrite(rbindlist(scores),file.path(O,'03_sex/fixed_module_donor_scores.tsv'),sep='\t')
fwrite(rbindlist(counts),file.path(O,'03_sex/sex_disease_cell_counts.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(O,'logs/R_sex_session.txt'))

print(tab[,.(n=.N,estimable=sum(estimable),q_lt05=sum(BH_q<.05,na.rm=TRUE)),by=scenario])
print(tab[scenario=='interaction'][order(p)][1:6,.(module_id,effect,ci_low,ci_high,p,BH_q,n,residual_df,estimable)])
