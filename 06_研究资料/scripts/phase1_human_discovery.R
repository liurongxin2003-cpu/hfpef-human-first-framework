#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
.libPaths(c(Sys.getenv("HFPEF_R_LIB", unset = .libPaths()[1]), .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(msigdbr)
  library(jsonlite)
})

CELL_TYPES <- c("Cardiomyocyte", "Endothelial1", "Fibroblast", "Macrophage", "Pericyte")
COLLECTIONS <- c("Hallmark", "Reactome", "GO_BP")
GLOBAL_DONORS <- NULL
OUT_ROOT <- "results/phase1"
PB_ROOT <- file.path(OUT_ROOT, "pseudobulk")
DE_ROOT <- file.path(OUT_ROOT, "differential")
GSEA_ROOT <- file.path(OUT_ROOT, "enrichment")
QC_ROOT <- file.path(OUT_ROOT, "qc")
LOO_ROOT <- file.path(OUT_ROOT, "loo")
SRC_ROOT <- file.path(OUT_ROOT, "figure_source")
META_MANIFEST <- "metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv"
CATALOG_PATH <- "metadata/HFpEF_human_program_catalog_v1.tsv"
LOO_PATH <- "metadata/HFpEF_LOO_stability_v1.tsv"
for (d in c(DE_ROOT, GSEA_ROOT, QC_ROOT, LOO_ROOT, SRC_ROOT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

stable_seed <- function(...) {
  x <- paste(..., collapse = "|")
  as.integer(10000 + sum(utf8ToInt(x)) %% 900000)
}

robust_z <- function(x) {
  med <- median(x, na.rm = TRUE)
  spread <- mad(x, center = med, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(spread) || spread == 0) return(rep(0, length(x)))
  (x - med) / spread
}

fit_one <- function(counts, meta) {
  stopifnot(identical(colnames(counts), meta$donor_id))
  meta <- copy(meta)
  meta[, original_disease := relevel(factor(original_disease), ref = "control")]
  meta[, sex := factor(sex)]
  meta[, biosample_id := factor(biosample_id)]
  design <- model.matrix(~ original_disease + sex + biosample_id, data = meta)
  if (qr(design)$rank != ncol(design)) stop("Non-full-rank design")
  residual_df <- nrow(design) - ncol(design)
  if (residual_df < 10) stop("Residual degrees of freedom below frozen minimum")
  coef_name <- "original_diseasehfpef"
  if (!coef_name %in% colnames(design)) stop("HFpEF coefficient absent")
  y <- DGEList(counts = counts)
  keep <- filterByExpr(y, design = design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- suppressWarnings(calcNormFactors(y, method = "TMM"))
  v <- voom(y, design = design, plot = FALSE)
  fit <- lmFit(v, design)
  invisible(capture.output(fit <- eBayes(fit, robust = TRUE), type = "output"))
  tt <- as.data.table(topTable(fit, coef = coef_name, number = Inf, sort.by = "none"), keep.rownames = "gene_symbol")
  setnames(tt, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
           c("log2FC", "average_expression", "moderated_t", "p_value", "fdr", "B_statistic"))
  list(
    table = tt,
    E = v$E,
    keep = keep,
    design = design,
    residual_df = residual_df,
    norm_factors = y$samples$norm.factors,
    effective_library_size = y$samples$lib.size * y$samples$norm.factors,
    meta = meta,
    coef_name = coef_name
  )
}

rank_vector <- function(tt) {
  tt <- copy(tt)
  setorder(tt, -moderated_t, gene_symbol)
  stats <- tt$moderated_t
  names(stats) <- tt$gene_symbol
  stats
}

pathway_coverage <- function(pathways, universe) {
  data.table(
    gs_name = names(pathways),
    set_size = lengths(pathways),
    measured_genes = vapply(pathways, function(x) sum(unique(x) %in% universe), integer(1)),
    coverage_fraction = vapply(pathways, function(x) sum(unique(x) %in% universe) / length(unique(x)), numeric(1))
  )[, coverage_pass := measured_genes >= 15 & coverage_fraction >= 0.50]
}

run_collection <- function(pathways, stats, cell_type, collection, seed_tag = "full") {
  coverage <- pathway_coverage(pathways, names(stats))
  eligible_names <- coverage[coverage_pass == TRUE, gs_name]
  test_paths <- lapply(pathways[eligible_names], function(x) intersect(unique(x), names(stats)))
  result <- NULL
  if (length(test_paths)) {
    set.seed(stable_seed(cell_type, collection, seed_tag))
    fg <- suppressWarnings(fgseaMultilevel(
      pathways = test_paths, stats = stats, minSize = 15, maxSize = 500,
      eps = 0, nproc = 1
    ))
    result <- as.data.table(fg)
    if (nrow(result)) {
      setnames(result, "pathway", "gs_name")
      result[, leading_edge_genes := vapply(leadingEdge, paste, character(1), collapse = ";")]
      result[, leadingEdge := NULL]
    }
  }
  full <- merge(coverage, result, by = "gs_name", all.x = TRUE, sort = FALSE)
  full[, `:=`(cell_type = cell_type, collection = collection, seed_tag = seed_tag)]
  setcolorder(full, c("cell_type", "collection", "gs_name", "set_size", "measured_genes",
                     "coverage_fraction", "coverage_pass", setdiff(names(full),
                     c("cell_type", "collection", "gs_name", "set_size", "measured_genes",
                       "coverage_fraction", "coverage_pass"))))
  full
}

message("Loading MSigDB collections...")
msig_h <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))
msig_r <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME"))
msig_g <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"))
MSIG_VERSION <- unique(c(msig_h$db_version, msig_r$db_version, msig_g$db_version))
pathways <- list(
  Hallmark = split(unique(msig_h[, .(gs_name, gene_symbol)]), by = "gs_name", keep.by = FALSE),
  Reactome = split(unique(msig_r[, .(gs_name, gene_symbol)]), by = "gs_name", keep.by = FALSE),
  GO_BP = split(unique(msig_g[, .(gs_name, gene_symbol)]), by = "gs_name", keep.by = FALSE)
)
pathways <- lapply(pathways, function(x) lapply(x, function(dt) unique(dt$gene_symbol)))
gene_set_manifest <- data.table(
  collection = COLLECTIONS,
  msigdb_version = as.character(MSIG_VERSION[1]),
  gene_sets = vapply(pathways, length, integer(1)),
  role = c("PRIMARY", "PRIMARY", "SUPPORTING_ONLY")
)
fwrite(gene_set_manifest, file.path(GSEA_ROOT, "MSigDB_collection_manifest.tsv"), sep = "\t")

manifest <- fread(META_MANIFEST, colClasses = list(character = "donor_id"))
manifest[, included := as.logical(included)]
GLOBAL_DONORS <- sort(unique(manifest$donor_id))
if (length(GLOBAL_DONORS) != 43) stop("Global donor universe is not 43")

fits <- list()
gsea_full <- list()
model_summary <- list()
qc_all <- list()
pca_all <- list()
mds_all <- list()
cor_all <- list()
norm_all <- list()

for (cell_type in CELL_TYPES) {
  message("Full model: ", cell_type)
  file <- file.path(PB_ROOT, paste0(cell_type, "_pseudobulk_counts.tsv.gz"))
  dt <- fread(file, header = TRUE, colClasses = list(character = c("gene_symbol", "gene_id")))
  gene_annot <- dt[, .(gene_symbol, gene_id)]
  count_cols <- setdiff(names(dt), c("gene_symbol", "gene_id"))
  counts <- as.matrix(dt[, ..count_cols])
  storage.mode(counts) <- "integer"
  rownames(counts) <- dt$gene_symbol
  meta <- manifest[original_cell_type == cell_type & included == TRUE]
  meta <- meta[match(count_cols, donor_id)]
  if (anyNA(meta$donor_id)) stop("Count columns do not match manifest")
  fit <- fit_one(counts, meta)
  fits[[cell_type]] <- fit

  full_gene <- merge(gene_annot, fit$table, by = "gene_symbol", all.x = TRUE, sort = FALSE)
  full_gene[, filter_pass := gene_symbol %in% fit$table$gene_symbol]
  setcolorder(full_gene, c("gene_symbol", "gene_id", "filter_pass", "log2FC", "average_expression",
                           "moderated_t", "p_value", "fdr", "B_statistic"))
  fwrite(full_gene, file.path(DE_ROOT, paste0(cell_type, "_genome_wide_limma_voom.tsv.gz")), sep = "\t")

  design_dt <- as.data.table(fit$design)
  design_dt[, donor_id := fit$meta$donor_id]
  setcolorder(design_dt, c("donor_id", setdiff(names(design_dt), "donor_id")))
  fwrite(design_dt, file.path(QC_ROOT, paste0(cell_type, "_design_matrix.tsv")), sep = "\t")
  model_summary[[cell_type]] <- data.table(
    cell_type = cell_type, samples = ncol(counts), hfpef = sum(meta$original_disease == "hfpef"),
    control = sum(meta$original_disease == "control"), genes_total = nrow(counts),
    genes_modeled = sum(fit$keep), design_columns = ncol(fit$design),
    design_rank = qr(fit$design)$rank, residual_df = fit$residual_df
  )

  stats <- rank_vector(fit$table)
  for (collection in COLLECTIONS) {
    gs <- run_collection(pathways[[collection]], stats, cell_type, collection, "full")
    gsea_full[[paste(cell_type, collection, sep = "|")]] <- gs
    fwrite(gs, file.path(GSEA_ROOT, paste0(cell_type, "_", collection, "_fgsea.tsv.gz")), sep = "\t")
  }

  corr <- cor(fit$E, method = "pearson")
  fwrite(as.data.table(corr, keep.rownames = "sample_id"),
         file.path(QC_ROOT, paste0(cell_type, "_sample_correlation.tsv.gz")), sep = "\t")
  cor_long <- as.data.table(as.table(corr))
  setnames(cor_long, c("sample_id_1", "sample_id_2", "correlation"))
  cor_long[, cell_type := cell_type]
  cor_all[[cell_type]] <- cor_long

  variable_order <- order(apply(fit$E, 1, var), decreasing = TRUE)
  variable_order <- head(variable_order, min(500, length(variable_order)))
  pc <- prcomp(t(fit$E[variable_order, , drop = FALSE]), center = TRUE, scale. = FALSE)
  pc_dt <- as.data.table(pc$x[, seq_len(min(5, ncol(pc$x))), drop = FALSE], keep.rownames = "donor_id")
  pc_dt <- merge(pc_dt, meta[, .(donor_id, original_disease, sex, biosample_id)], by = "donor_id", sort = FALSE)
  pc_dt[, `:=`(cell_type = cell_type, pc1_variance = 100 * summary(pc)$importance[2, 1],
                pc2_variance = 100 * summary(pc)$importance[2, 2])]
  pca_all[[cell_type]] <- pc_dt

  mds <- plotMDS(fit$E, plot = FALSE)
  mds_dt <- data.table(donor_id = colnames(fit$E), MDS1 = mds$x, MDS2 = mds$y)
  mds_dt <- merge(mds_dt, meta[, .(donor_id, original_disease, sex, biosample_id)], by = "donor_id", sort = FALSE)
  mds_dt[, cell_type := cell_type]
  mds_all[[cell_type]] <- mds_dt

  lib <- colSums(counts)
  detected <- colSums(counts > 0)
  diag_corr <- vapply(seq_len(nrow(corr)), function(i) median(corr[i, -i], na.rm = TRUE), numeric(1))
  corr_cut <- quantile(diag_corr, 0.25) - 1.5 * IQR(diag_corr)
  qc_dt <- meta[, .(donor_id, original_disease, sex, biosample_id, original_cell_type,
                    nuclei_number, total_counts, library_size, expressed_genes)]
  qc_dt[, `:=`(
    observed_library_size = as.numeric(lib),
    observed_detected_genes = as.integer(detected),
    log_library_robust_z = robust_z(log10(lib)),
    detected_gene_robust_z = robust_z(detected),
    median_sample_correlation = diag_corr,
    correlation_flag_threshold = as.numeric(corr_cut)
  )]
  qc_dt[, diagnostic_flag := abs(log_library_robust_z) > 3.5 |
           abs(detected_gene_robust_z) > 3.5 | median_sample_correlation < correlation_flag_threshold]
  qc_dt[, excluded_after_qc := FALSE]
  qc_dt[, exclusion_reason_after_qc := "NONE"]
  qc_all[[cell_type]] <- qc_dt

  norm_all[[cell_type]] <- data.table(
    donor_id = meta$donor_id, cell_type = cell_type, raw_library_size = as.numeric(lib),
    TMM_normalization_factor = fit$norm_factors,
    effective_library_size = fit$effective_library_size
  )
}

fwrite(rbindlist(model_summary), file.path(QC_ROOT, "model_design_summary.tsv"), sep = "\t")
fwrite(rbindlist(qc_all), file.path(QC_ROOT, "donor_outlier_diagnostics.tsv"), sep = "\t")
fwrite(rbindlist(pca_all, fill = TRUE), file.path(SRC_ROOT, "pseudobulk_PCA_source.tsv"), sep = "\t")
fwrite(rbindlist(mds_all, fill = TRUE), file.path(SRC_ROOT, "pseudobulk_MDS_source.tsv"), sep = "\t")
fwrite(rbindlist(cor_all), file.path(SRC_ROOT, "sample_correlation_long.tsv.gz"), sep = "\t")
fwrite(rbindlist(norm_all), file.path(QC_ROOT, "TMM_normalization_factors.tsv"), sep = "\t")

full_gsea_dt <- rbindlist(gsea_full, fill = TRUE)
primary_all <- full_gsea_dt[collection %in% c("Hallmark", "Reactome")]
primary_all[, full_gate_pass := coverage_pass == TRUE & !is.na(padj) & padj <= 0.05 & abs(NES) >= 1.50]
initial_candidates <- primary_all[full_gate_pass == TRUE]
fwrite(initial_candidates, file.path(LOO_ROOT, "initial_primary_program_candidates.tsv"), sep = "\t")

loo_rows <- list()
if (nrow(initial_candidates)) {
  for (cell_type in CELL_TYPES) {
    ct <- cell_type
    candidates <- initial_candidates[cell_type == ct]
    if (!nrow(candidates)) next
    cache_file <- file.path(LOO_ROOT, paste0(cell_type, "_LOO_raw_cache.tsv.gz"))
    if (file.exists(cache_file)) {
      message("Using completed LOO cache: ", cell_type)
      loo_rows[[cell_type]] <- fread(cache_file)
      next
    }
    ct_rows <- list()
    full_fit <- fits[[cell_type]]
    count_file <- file.path(PB_ROOT, paste0(cell_type, "_pseudobulk_counts.tsv.gz"))
    dt <- fread(count_file, header = TRUE, colClasses = list(character = c("gene_symbol", "gene_id")))
    count_cols <- setdiff(names(dt), c("gene_symbol", "gene_id"))
    counts <- as.matrix(dt[, ..count_cols]); storage.mode(counts) <- "integer"; rownames(counts) <- dt$gene_symbol
    meta <- manifest[original_cell_type == cell_type & included == TRUE]
    meta <- meta[match(count_cols, donor_id)]
    full_candidate <- candidates[, .(cell_type, collection, gs_name, full_NES = NES,
                                      full_padj = padj, full_leading_edge_genes = leading_edge_genes)]
    full_candidate[, full_rank_within_candidates := frank(-abs(full_NES), ties.method = "min")]
    for (omitted in GLOBAL_DONORS) {
      donor_present <- omitted %in% meta$donor_id
      if (!donor_present) {
        one <- copy(full_candidate)
        one[, `:=`(omitted_donor = omitted, donor_present = FALSE, fit_changed = FALSE,
                   loo_NES = full_NES, loo_padj = full_padj,
                   loo_rank_within_candidates = full_rank_within_candidates)]
        ct_rows[[omitted]] <- one
        next
      }
      keep_cols <- meta$donor_id != omitted
      loo_fit <- fit_one(counts[, keep_cols, drop = FALSE], meta[keep_cols])
      stats <- rank_vector(loo_fit$table)
      pieces <- list()
      for (collection in c("Hallmark", "Reactome")) {
        coll <- collection
        wanted <- candidates[collection == coll, gs_name]
        if (!length(wanted)) next
        res <- run_collection(pathways[[collection]][wanted], stats, cell_type, collection,
                              paste0("loo_", omitted))
        res <- res[, .(collection, gs_name, loo_NES = NES, loo_padj = padj)]
        pieces[[collection]] <- res
      }
      one <- merge(full_candidate, rbindlist(pieces, fill = TRUE),
                   by = c("collection", "gs_name"), all.x = TRUE, sort = FALSE)
      one[, `:=`(cell_type = cell_type, omitted_donor = omitted, donor_present = TRUE, fit_changed = TRUE)]
      one[, loo_rank_within_candidates := frank(-abs(loo_NES), ties.method = "min", na.last = "keep")]
      ct_rows[[omitted]] <- one
    }
    ct_loo <- rbindlist(ct_rows, fill = TRUE)
    fwrite(ct_loo, cache_file, sep = "\t")
    loo_rows[[cell_type]] <- ct_loo
  }
}

loo_dt <- if (length(loo_rows)) rbindlist(loo_rows, fill = TRUE) else data.table()
loo_summary <- data.table()
if (nrow(loo_dt)) {
  loo_dt[, `:=`(
    direction_match = !is.na(loo_NES) & sign(loo_NES) == sign(full_NES),
    nes_change = loo_NES - full_NES,
    abs_nes_change = abs(loo_NES - full_NES),
    loo_significant_005 = !is.na(loo_padj) & loo_padj <= 0.05
  )]
  loo_summary <- loo_dt[, {
    idx <- if (all(is.na(abs_nes_change))) NA_integer_ else which.max(abs_nes_change)
    dir_count <- sum(direction_match, na.rm = TRUE)
    med_abs <- median(abs(loo_NES), na.rm = TRUE)
    included_rows <- donor_present == TRUE
    reversal <- any(sign(loo_NES[included_rows]) != sign(full_NES[included_rows]), na.rm = TRUE)
    classification <- if (dir_count >= 39 && is.finite(med_abs) && med_abs >= 1.25) {
      "ROBUST"
    } else if (dir_count >= 39) {
      "DIRECTION_STABLE_BUT_WEAK"
    } else if (reversal || any(included_rows)) {
      "DONOR_DEPENDENT"
    } else {
      "NOT_SUPPORTED"
    }
    list(
      loo_evaluable = sum(!is.na(loo_NES)),
      direction_match_count = dir_count,
      direction_consistency = dir_count / 43,
      median_abs_loo_NES = med_abs,
      loo_significance_fraction = mean(loo_significant_005),
      median_loo_rank = as.numeric(median(loo_rank_within_candidates, na.rm = TRUE)),
      maximum_abs_NES_change = if (is.na(idx)) NA_real_ else abs_nes_change[idx],
      maximum_influence_donor = if (is.na(idx)) NA_character_ else omitted_donor[idx],
      maximum_influence_donor_present = if (is.na(idx)) NA else donor_present[idx],
      any_included_donor_direction_reversal = reversal,
      stability_classification = classification
    )
  }, by = .(cell_type, collection, gs_name, full_NES, full_padj, full_leading_edge_genes)]
  loo_dt <- merge(loo_dt, loo_summary,
                  by = c("cell_type", "collection", "gs_name", "full_NES", "full_padj", "full_leading_edge_genes"),
                  all.x = TRUE, sort = FALSE)
}

catalog <- copy(primary_all)
catalog <- merge(catalog, loo_summary,
                 by = c("cell_type", "collection", "gs_name"), all.x = TRUE, sort = FALSE,
                 suffixes = c("", "_loo"))
catalog[is.na(full_gate_pass) | full_gate_pass == FALSE, stability_classification := "NOT_SUPPORTED"]
catalog[full_gate_pass == TRUE & is.na(stability_classification), stability_classification := "NOT_SUPPORTED"]
catalog[, `:=`(redundancy_cluster = NA_character_, redundancy_representative = FALSE)]

robust_idx <- which(catalog$stability_classification == "ROBUST")
if (length(robust_idx)) {
  for (cell_type in unique(catalog[robust_idx, cell_type])) {
    idx <- robust_idx[catalog[robust_idx, cell_type] == cell_type]
    sets <- lapply(catalog$leading_edge_genes[idx], function(x) unique(strsplit(ifelse(is.na(x), "", x), ";", fixed = TRUE)[[1]]))
    n <- length(idx)
    adjacency <- matrix(FALSE, n, n); diag(adjacency) <- TRUE
    if (n > 1) {
      for (i in seq_len(n - 1)) for (j in (i + 1):n) {
        union_n <- length(union(sets[[i]], sets[[j]]))
        jac <- if (union_n == 0) 0 else length(intersect(sets[[i]], sets[[j]])) / union_n
        if (jac >= 0.50) adjacency[i, j] <- adjacency[j, i] <- TRUE
      }
    }
    seen <- rep(FALSE, n); comp <- 0
    for (i in seq_len(n)) {
      if (seen[i]) next
      comp <- comp + 1
      queue <- i; members <- integer()
      while (length(queue)) {
        q <- queue[1]; queue <- queue[-1]
        if (seen[q]) next
        seen[q] <- TRUE; members <- c(members, q)
        queue <- c(queue, which(adjacency[q, ] & !seen))
      }
      global <- idx[members]
      cluster_id <- sprintf("%s_R%02d", cell_type, comp)
      catalog$redundancy_cluster[global] <- cluster_id
      ord <- order(catalog$padj[global], -abs(catalog$NES[global]), catalog$gs_name[global])
      catalog$redundancy_representative[global[ord[1]]] <- TRUE
    }
  }
}

catalog[, phase2_status := fifelse(
  stability_classification == "ROBUST" & redundancy_representative,
  "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE",
  fifelse(stability_classification == "ROBUST", "REDUNDANT_ROBUST_NONREPRESENTATIVE", "NOT_ELIGIBLE")
)]
catalog[, program_id := NA_character_]
rep_idx <- which(catalog$phase2_status == "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE")
if (length(rep_idx)) {
  ordered <- rep_idx[order(catalog$cell_type[rep_idx], catalog$padj[rep_idx],
                           -abs(catalog$NES[rep_idx]), catalog$gs_name[rep_idx])]
  catalog$program_id[ordered] <- sprintf("HFpEF_HP%03d", seq_along(ordered))
}
catalog[, abs_NES := abs(NES)]
setorder(catalog, cell_type, -full_gate_pass, stability_classification, padj, -abs_NES, gs_name)
fwrite(catalog, CATALOG_PATH, sep = "\t")

if (nrow(loo_dt)) {
  loo_dt <- merge(loo_dt, catalog[, .(cell_type, collection, gs_name, program_id,
                                      redundancy_cluster, redundancy_representative, phase2_status)],
                  by = c("cell_type", "collection", "gs_name"), all.x = TRUE, sort = FALSE)
  setorder(loo_dt, cell_type, collection, gs_name, omitted_donor)
  fwrite(loo_dt, LOO_PATH, sep = "\t")
} else {
  fwrite(data.table(cell_type = character(), collection = character(), gs_name = character()), LOO_PATH, sep = "\t")
}

program_scores <- list()
representatives <- catalog[phase2_status == "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE"]
if (nrow(representatives)) {
  for (i in seq_len(nrow(representatives))) {
    row <- representatives[i]
    fit <- fits[[row$cell_type]]
    genes <- intersect(strsplit(row$leading_edge_genes, ";", fixed = TRUE)[[1]], rownames(fit$E))
    if (!length(genes)) next
    E <- fit$E[genes, , drop = FALSE]
    gene_mean <- rowMeans(E)
    gene_sd <- apply(E, 1, sd)
    gene_sd[!is.finite(gene_sd) | gene_sd == 0] <- 1
    Z <- sweep(sweep(E, 1, gene_mean, "-"), 1, gene_sd, "/")
    score <- colMeans(Z) * sign(row$NES)
    meta <- fit$meta[, .(donor_id, original_disease, sex, biosample_id)]
    program_scores[[row$program_id]] <- data.table(
      program_id = row$program_id, cell_type = row$cell_type, collection = row$collection,
      gs_name = row$gs_name, donor_id = colnames(E), program_activity = score,
      contributing_leading_edge_genes = length(genes)
    )[meta, on = "donor_id"]
  }
}
score_dt <- if (length(program_scores)) rbindlist(program_scores, fill = TRUE) else
  data.table(program_id = character(), cell_type = character(), collection = character(),
             gs_name = character(), donor_id = character(), program_activity = numeric())
fwrite(score_dt, file.path(SRC_ROOT, "donor_program_activity.tsv"), sep = "\t")

robust_reps <- catalog[phase2_status == "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE"]
robust_n <- nrow(robust_reps)
robust_celltypes <- uniqueN(robust_reps$cell_type)
verdict <- if (robust_n >= 3 && robust_celltypes >= 2) {
  "HUMAN_DISCOVERY_STRONG_PASS"
} else if (robust_n >= 1) {
  "HUMAN_DISCOVERY_LIMITED_PASS"
} else {
  "HUMAN_DISCOVERY_FAIL"
}
summary_obj <- list(
  verdict = verdict,
  robust_nonredundant_programs = robust_n,
  robust_cell_types = robust_celltypes,
  initial_primary_candidates = nrow(initial_candidates),
  msigdb_version = as.character(MSIG_VERSION[1]),
  package_versions = list(
    R = R.version.string,
    edgeR = as.character(packageVersion("edgeR")),
    limma = as.character(packageVersion("limma")),
    fgsea = as.character(packageVersion("fgsea")),
    msigdbr = as.character(packageVersion("msigdbr"))
  ),
  random_seed_rule = "10000 + UTF-8 codepoint sum(tag) modulo 900000",
  formal_cell_types = CELL_TYPES,
  phase2_started = FALSE
)
write_json(summary_obj, file.path(OUT_ROOT, "phase1_summary.json"), pretty = TRUE, auto_unbox = TRUE)
saveRDS(list(fits = fits, catalog = catalog, loo_summary = loo_summary,
             gene_set_manifest = gene_set_manifest, summary = summary_obj),
        file.path(OUT_ROOT, "phase1_analysis_objects.rds"), compress = "xz")
cat(toJSON(summary_obj, pretty = TRUE, auto_unbox = TRUE), "\n")
