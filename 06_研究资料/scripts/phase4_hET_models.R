options(stringsAsFactors = FALSE)
.libPaths(c(normalizePath(".r_libs"), Sys.getenv("HFPEF_R_LIB", unset = .libPaths()[1]), .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(fgsea)
  library(jsonlite)
})

root <- "."
out <- file.path(root, "results", "phase4")
dir.create(file.path(out, "differential"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "enrichment"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "expression"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "qc"), recursive = TRUE, showWarnings = FALSE)

expr_dt <- fread(file.path(out, "preflight", "GSE329125_selected_gene_expression_v1.tsv.gz"))
manifest <- fread(file.path(root, "metadata", "HFpEF_hET_sample_manifest_v1.tsv"))
coverage <- fread(file.path(root, "metadata", "HFpEF_hET_module_coverage_v1.tsv"))

manifest[, group := factor(group, levels = c("CTRL", "FIBRO", "HFPEF", "HFPEF_SGLT2I"))]
setorder(manifest, group, biological_replicate)
sample_cols <- manifest$sample_id
stopifnot(length(sample_cols) == 12L, all(sample_cols %in% names(expr_dt)))

expression_matrix <- as.matrix(expr_dt[, ..sample_cols])
storage.mode(expression_matrix) <- "double"
rownames(expression_matrix) <- expr_dt$human_gene_symbol
stopifnot(all(is.finite(expression_matrix)), !anyDuplicated(rownames(expression_matrix)))

design <- model.matrix(~0 + group, data = manifest)
colnames(design) <- levels(manifest$group)
rownames(design) <- manifest$sample_id
stopifnot(qr(design)$rank == ncol(design))

fit <- lmFit(expression_matrix, design)
contrast_matrix <- makeContrasts(
  HFPEF_VS_CTRL = HFPEF - CTRL,
  SGLT2I_VS_HFPEF = HFPEF_SGLT2I - HFPEF,
  SGLT2I_VS_CTRL = HFPEF_SGLT2I - CTRL,
  FIBRO_VS_CTRL = FIBRO - CTRL,
  levels = design
)
fitc <- contrasts.fit(fit, contrast_matrix)
fitc <- eBayes(fitc, robust = TRUE)

gene_universe <- data.table(human_gene_symbol = rownames(expression_matrix), probe_id = expr_dt$probe_id)
for (contrast_name in colnames(contrast_matrix)) {
  tt <- topTable(fitc, coef = contrast_name, number = Inf, sort.by = "none")
  tt$human_gene_symbol <- rownames(tt)
  tt$standard_error <- abs(tt$logFC / tt$t)
  tt$standard_error[!is.finite(tt$standard_error)] <- NA_real_
  modelled <- data.table(
    human_gene_symbol = tt$human_gene_symbol,
    expression_difference = tt$logFC,
    standard_error = tt$standard_error,
    average_expression = tt$AveExpr,
    moderated_t = tt$t,
    p_value = tt$P.Value,
    fdr = tt$adj.P.Val,
    B_statistic = tt$B,
    modelled_status = "MODELLED"
  )
  full <- merge(gene_universe, modelled, by = "human_gene_symbol", all.x = TRUE, sort = FALSE)
  fwrite(full, file.path(out, "differential", paste0(contrast_name, "_complete_limma.tsv.gz")), sep = "\t")
}

fwrite(expr_dt, file.path(out, "expression", "GSE329125_selected_gene_expression_v1.tsv.gz"), sep = "\t")
fwrite(data.table(sample_id = rownames(design), as.data.table(design)),
       file.path(out, "qc", "GSE329125_design_matrix.tsv"), sep = "\t")

pca <- prcomp(t(expression_matrix), center = TRUE, scale. = FALSE)
pca_dt <- data.table(sample_id = rownames(pca$x), group = as.character(manifest$group),
                     PC1 = pca$x[,1], PC2 = pca$x[,2],
                     PC1_variance_percent = 100*pca$sdev[1]^2/sum(pca$sdev^2),
                     PC2_variance_percent = 100*pca$sdev[2]^2/sum(pca$sdev^2))
fwrite(pca_dt, file.path(out, "qc", "GSE329125_PCA_source.tsv"), sep = "\t")

paths <- lapply(seq_len(nrow(coverage)), function(i) {
  x <- coverage$measured_core_gene_symbols[i]
  unique(strsplit(x, ";", fixed = TRUE)[[1]])
})
names(paths) <- coverage$module_id

seed_from_tag <- function(tag) {
  cps <- utf8ToInt(enc2utf8(tag))
  as.integer(40000 + sum(cps) %% 900000)
}
for (contrast_name in colnames(contrast_matrix)) {
  ranks <- fitc$t[, contrast_name]
  names(ranks) <- rownames(fitc$t)
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  set.seed(seed_from_tag(contrast_name))
  fg <- as.data.table(fgseaMultilevel(pathways = paths, stats = ranks, minSize = 10,
                                      maxSize = 1000, eps = 0, scoreType = "std", nproc = 1))
  if (nrow(fg)) {
    fg[, leading_edge_human_genes := vapply(leadingEdge, paste, collapse = ";", character(1))]
    fg[, leadingEdge := NULL]
    setnames(fg, "pathway", "module_id")
  }
  all_modules <- data.table(module_id = coverage$module_id)
  fg <- merge(all_modules, fg, by = "module_id", all.x = TRUE, sort = FALSE)
  fg[, `:=`(contrast = contrast_name, multiple_testing_stratum = paste0("HET_TWO_MODULES_", contrast_name),
            seed = seed_from_tag(contrast_name))]
  fwrite(fg, file.path(out, "enrichment", paste0(contrast_name, "_two_module_fgsea.tsv")), sep = "\t")
}

summary <- list(
  formal_hET_contrasts_fitted = TRUE,
  GSE249412_accessed = FALSE,
  samples = nrow(manifest),
  group_counts = as.list(table(manifest$group)),
  platform = "GPL21185",
  processed_scale = "GEO Normalized signal intensity; no renormalization",
  probe_rows = 58341,
  collapsed_unique_genes = nrow(expression_matrix),
  design = "~0 + group",
  design_rank = qr(design)$rank,
  residual_df = fitc$df.residual[1],
  fixed_contrasts = colnames(contrast_matrix),
  formal_modules = coverage$module_id,
  package_versions = list(R = R.version.string, limma = as.character(packageVersion("limma")),
                          fgsea = as.character(packageVersion("fgsea")))
)
write_json(summary, file.path(out, "phase4_hET_model_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat(toJSON(summary, pretty = TRUE, auto_unbox = TRUE), "\n")
