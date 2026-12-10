Sys.setlocale('LC_ALL','English_United States.utf8')
source('scripts/shared.R',encoding='UTF-8')
args<-commandArgs(trailingOnly=TRUE);ds<-args[1]
meta<-manifest[dataset==ds & phase2_included==TRUE];setorder(meta,group,sample_id)
cols<-meta$matrix_column;dt<-read(paste0('results/phase2/preflight/counts_formal_contrasts/',ds,'_formal_counts.tsv.gz'));ct<-as.matrix(dt[,..cols]);rownames(ct)<-dt$mouse_gene_symbol
labels<-as.integer(meta$group=='HFPEF');all<-combn(seq_along(labels),sum(labels));oi<-which(apply(all,2,function(x)identical(as.integer(x),which(labels==1))))
exact<-ds!='GSE245034'
set.seed(2026110402L)
ids<-if(exact)seq_len(ncol(all)) else c(oi,sample(seq_len(ncol(all)),999,replace=TRUE))
alloc<-data.table(draw=seq_along(ids),allocation_id=ids,is_observed_allocation=ids==oi,HFPEF_sample_ids=apply(all[,ids,drop=FALSE],2,function(j)paste(meta$sample_id[j],collapse=';')),enumeration=if(exact)'EXACT' else 'MONTE_CARLO_WITH_REPLACEMENT')
fwrite(alloc,paste0('02_permutation/',ds,'_allocations.tsv'),sep='\t')
file<-paste0('02_permutation/',ds,'_module_results.tsv');done<-0
if(file.exists(file)){oldr<-fread(file);stopifnot(all(oldr[,.N,by=draw]$N==26));done<-max(oldr$draw)}
for(k in seq_along(ids)){
 if(k<=done)next
 lab<-rep(0L,length(labels));lab[all[,ids[k]]]<-1L
 ff<-fitcounts(ct,model.matrix(~lab))
 # Fixed common enrichment RNG for the entire allocation orbit; no threshold changes.
 rr<-evaluate(ff,ds,lab,0);rr[,`:=`(draw=k,allocation_id=ids[k],is_observed_allocation=ids[k]==oi,enumeration=if(exact)'EXACT' else 'MONTE_CARLO_WITH_REPLACEMENT')]
 fwrite(rr,file,sep='\t',append=k>1)
 if(k%%10==0)message(ds,' ',k,'/',length(ids))
}
capture.output(sessionInfo(),file=paste0('logs/',ds,'_session.txt'))
message('COMPLETE ',ds)
