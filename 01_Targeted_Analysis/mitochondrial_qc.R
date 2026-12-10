Sys.setlocale('LC_ALL','English United States.utf8')
args <- commandArgs(trailingOnly=TRUE)
root <- args[1]
out <- args[2]
.libPaths(c(args[3], .libPaths()))
suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
rd <- function(path) fread(file.path(root,path),header=TRUE,sep='\t')
meta <- rd('HFpEF_pseudobulk_sample_manifest_v1.tsv')[included==TRUE & original_cell_type=='Cardiomyocyte']
counts <- rd('Cardiomyocyte_pseudobulk_counts.tsv.gz')
cols <- as.character(meta$donor_id)
cts <- as.matrix(counts[,..cols])
rownames(cts) <- counts$gene_symbol
stopifnot(all(colSums(cts>0)==meta$expressed_genes))
m <- rd('HFpEF_projection_modules_v1.tsv')[module_id=='HFPM_CM_DOWN_014']
core <- strsplit(m$core_genes,';',fixed=TRUE)[[1]]
meta[, disease:=as.integer(original_disease=='hfpef')]
meta[, sex:=factor(sex)]
meta[, pool:=factor(biosample_id)]
base <- model.matrix(~disease+sex+pool,meta)
adj <- cbind(base, detected_genes=as.numeric(scale(log1p(meta$expressed_genes))))
expr <- function(design) {
  y0 <- DGEList(cts)
  keep <- filterByExpr(y0,design=design)
  y <- calcNormFactors(y0[keep,,keep.lib.sizes=FALSE])
  voom(y,design,plot=FALSE)$E
}
e0 <- expr(base)
e1 <- expr(adj)
g <- intersect(core,rownames(e0))
stopifnot(length(g)==25,identical(g,intersect(core,rownames(e1))))
score <- function(e) -colMeans(t(scale(t(e[g,,drop=FALSE]))))
s0 <- score(e0)
s1 <- score(e1)
result <- function(s,design,label) {
  fit <- lm.fit(design,s)
  df <- length(s)-fit$rank
  se <- sqrt(sum(fit$residuals^2)/df*solve(crossprod(design))[2,2])
  b <- unname(fit$coefficients[2])
  data.table(model=label,n=length(s),core_genes=length(g),residual_df=df,effect=b,se=se,
             ci_low=b-qt(.975,df)*se,ci_high=b+qt(.975,df)*se,p=2*pt(-abs(b/se),df))
}
result_table <- rbind(result(s0,base,'Sex and pool'),
                      result(s0,adj,'Same score plus detected genes'),
                      result(s1,adj,'R1 detected genes with original QC-design preprocessing'))
result_table[, change_from_base:=effect-effect[1]]
result_table[, percent_change:=100*change_from_base/effect[1]]
r1 <- rd('human_QC_sensitivity.tsv')[module_id=='HFPM_CM_DOWN_014' & analysis %in% c('baseline','expressed_genes')]
stopifnot(max(abs(result_table$effect[c(1,3)]-r1$effect))<1e-10)
result_table[, scale:='Mean of 25 gene-wise standardized voom logCPM values, oriented toward the discovery decrease']
result_table[, detected_genes:='Sample SD z score of log1p(number of positive-count genes in donor cardiomyocyte pseudobulk before filtering)']
dir.create(out, recursive=TRUE, showWarnings=FALSE)
fwrite(result_table,file.path(out,'mitochondrial_effect_comparison.tsv'),sep='\t')
print(result_table[,1:11])
cat('Genes retained',nrow(e0),nrow(e1),'max score difference',max(abs(s0-s1)),'\n')

