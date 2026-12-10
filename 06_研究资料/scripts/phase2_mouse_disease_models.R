#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
.libPaths(c(normalizePath(".r_libs"), Sys.getenv("HFPEF_R_LIB", unset = .libPaths()[1]), .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(jsonlite)
})

root <- "."
results <- file.path(root, "results", "phase2")
dir.create(file.path(results, "differential"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results, "enrichment"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results, "qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(results, "mouse_expression"), recursive = TRUE, showWarnings = FALSE)

manifest <- fread(file.path(root, "metadata", "HFpEF_mouse_sample_manifest_v1.tsv"))
coverage <- fread(file.path(root, "metadata", "HFpEF_module_ortholog_coverage_v1.tsv"))
datasets <- c("GSE245034", "GSE249409", "GSE236584")

seed_from_tag <- function(tag) {
  cps <- utf8ToInt(enc2utf8(tag))
  as.integer(10000 + sum(cps) %% 900000)
}

model_summaries <- list()
normalization_rows <- list()
pca_rows <- list()

for (ds in datasets) {
  dataset <- ds
  message("Formal mouse disease model: ", ds)
  sample_meta <- manifest[which(manifest[["dataset"]] == ds & manifest[["phase2_included"]] == TRUE)]
  setorder(sample_meta, group, sample_id)
  count_file <- file.path(results, "preflight", "counts_formal_contrasts",
                          paste0(dataset, "_formal_counts.tsv.gz"))
  counts_dt <- fread(count_file)
  stopifnot(names(counts_dt)[1] == "mouse_gene_symbol")
  stopifnot(all(sample_meta$matrix_column %in% names(counts_dt)))
  sample_cols <- sample_meta$matrix_column
  count_matrix <- as.matrix(counts_dt[, ..sample_cols])
  storage.mode(count_matrix) <- "double"
  rownames(count_matrix) <- counts_dt$mouse_gene_symbol
  stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0))

  group <- factor(sample_meta$group, levels = c("CONTROL", "HFPEF"))
  design <- model.matrix(~ group)
  rownames(design) <- sample_meta$sample_id
  stopifnot(qr(design)$rank == ncol(design))

  y0 <- DGEList(counts = count_matrix, samples = data.frame(sample_meta), genes = rownames(count_matrix))
  keep <- filterByExpr(y0, design = design)
  y <- y0[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  v <- voom(y, design = design, plot = FALSE)
  fit <- lmFit(v, design)
  fit <- eBayes(fit, robust = TRUE)
  coef_name <- "groupHFPEF"
  tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  tt$mouse_gene_symbol <- rownames(tt)
  tt$standard_error <- abs(tt$logFC / tt$t)
  tt$standard_error[!is.finite(tt$standard_error)] <- NA_real_
  modelled <- data.table(
    mouse_gene_symbol = tt$mouse_gene_symbol,
    log2FC = tt$logFC,
    standard_error = tt$standard_error,
    average_expression = tt$AveExpr,
    moderated_t = tt$t,
    p_value = tt$P.Value,
    fdr = tt$adj.P.Val,
    B_statistic = tt$B,
    filter_pass = TRUE,
    modelled_status = "MODELLED"
  )
  full <- data.table(mouse_gene_symbol = counts_dt$mouse_gene_symbol)
  full <- merge(full, modelled, by = "mouse_gene_symbol", all.x = TRUE, sort = FALSE)
  full[is.na(filter_pass), `:=`(filter_pass = FALSE, modelled_status = "FILTERED_OUT")]
  fwrite(full, file.path(results, "differential", paste0(dataset, "_genome_wide_limma_voom.tsv.gz")),
         sep = "\t")

  expression_dt <- data.table(mouse_gene_symbol = rownames(v$E))
  expression_dt <- cbind(expression_dt, as.data.table(v$E))
  setnames(expression_dt, c("mouse_gene_symbol", sample_meta$sample_id))
  fwrite(expression_dt, file.path(results, "mouse_expression", paste0(dataset, "_voom_logCPM.tsv.gz")), sep = "\t")

  design_dt <- data.table(sample_id = rownames(design), as.data.table(design))
  fwrite(design_dt, file.path(results, "qc", paste0(dataset, "_design_matrix.tsv")), sep = "\t")
  normalization_rows[[dataset]] <- data.table(
    dataset = dataset,
    sample_id = sample_meta$sample_id,
    group = sample_meta$group,
    library_size = y$samples$lib.size,
    TMM_norm_factor = y$samples$norm.factors,
    effective_library_size = y$samples$lib.size * y$samples$norm.factors
  )
  pca <- prcomp(t(v$E), center = TRUE, scale. = FALSE)
  n_pc <- min(5L, ncol(pca$x))
  pca_dt <- data.table(dataset = dataset, sample_id = rownames(pca$x),
                       group = sample_meta$group, animal_id = sample_meta$animal_id)
  for (i in seq_len(n_pc)) pca_dt[[paste0("PC", i)]] <- pca$x[, i]
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  for (i in seq_len(n_pc)) pca_dt[[paste0("PC", i, "_variance_percent")]] <- variance[i]
  pca_rows[[dataset]] <- pca_dt

  ranks <- fit$t[, coef_name]
  names(ranks) <- rownames(fit$t)
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  for (tier in c("PRIMARY", "SECONDARY")) {
    cov_tier <- coverage[which(coverage[["dataset"]] == ds & coverage[["module_projection_tier"]] == tier)]
    pathways <- lapply(cov_tier$platform_measured_core_genes_mouse, function(x) {
      if (is.na(x) || x == "") character() else unique(strsplit(x, ";", fixed = TRUE)[[1]])
    })
    names(pathways) <- cov_tier$module_id
    set.seed(seed_from_tag(paste(dataset, tier, "fgsea", sep = "|")))
    fg <- fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 10, maxSize = 1000,
                          eps = 0, scoreType = "std", nproc = 1)
    fg <- as.data.table(fg)
    if (nrow(fg)) {
      fg[, leading_edge_mouse_genes := vapply(leadingEdge, paste, collapse = ";", character(1))]
      fg[, leadingEdge := NULL]
      setnames(fg, "pathway", "module_id")
    }
    out <- merge(cov_tier[, .(module_id, module_projection_tier, coverage_status,
                              human_core_gene_count, one_to_one_mapped_core_gene_count,
                              platform_measured_core_gene_count)],
                 fg, by = "module_id", all.x = TRUE, sort = FALSE)
    out[, dataset := ds]
    out[, seed := seed_from_tag(paste(ds, tier, "fgsea", sep = "|"))]
    fwrite(out, file.path(results, "enrichment", paste0(dataset, "_", tier, "_module_fgsea.tsv")), sep = "\t")
  }

  model_summaries[[dataset]] <- list(
    dataset = dataset,
    samples = nrow(sample_meta),
    control = sum(sample_meta$group == "CONTROL"),
    hfpef = sum(sample_meta$group == "HFPEF"),
    genes_total = nrow(count_matrix),
    genes_modelled = sum(keep),
    design_columns = ncol(design),
    design_rank = qr(design)$rank,
    residual_df = fit$df.residual[1],
    covariates = "group_only",
    treatment_columns_loaded = FALSE
  )
}

fwrite(rbindlist(normalization_rows), file.path(results, "qc", "mouse_TMM_normalization_factors.tsv"), sep = "\t")
fwrite(rbindlist(pca_rows, fill = TRUE), file.path(results, "qc", "mouse_pseudobulk_PCA_source.tsv"), sep = "\t")
fwrite(rbindlist(lapply(model_summaries, as.data.table), fill = TRUE),
       file.path(results, "qc", "mouse_model_design_summary.tsv"), sep = "\t")

summary <- list(
  formal_mouse_disease_effect_fitted = TRUE,
  treatment_analysis_run = FALSE,
  datasets = model_summaries,
  package_versions = list(
    R = R.version.string,
    edgeR = as.character(packageVersion("edgeR")),
    limma = as.character(packageVersion("limma")),
    fgsea = as.character(packageVersion("fgsea"))
  )
)
write_json(summary, file.path(results, "mouse_disease_model_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat(toJSON(summary, pretty = TRUE, auto_unbox = TRUE), "\n")
