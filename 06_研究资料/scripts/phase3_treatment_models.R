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
out <- file.path(root, "results", "phase3")
dir.create(file.path(out, "differential"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "enrichment"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "expression"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "qc"), recursive = TRUE, showWarnings = FALSE)

counts_dt <- fread(file.path(out, "preflight", "GSE245034_four_group_counts.tsv.gz"))
manifest <- fread(file.path(root, "metadata", "HFpEF_phase3_mouse_sample_manifest_v1.tsv"))
eligibility <- fread(file.path(root, "metadata", "HFpEF_phase3_treatment_eligibility_v1.tsv"))
membership <- fread(file.path(root, "metadata", "HFpEF_module_gene_membership_v1.tsv"))
ortholog <- fread(file.path(root, "metadata", "HFpEF_human_mouse_ortholog_map_v1.tsv"))

manifest[, phase3_group := factor(phase3_group, levels = c(
  "CONTROL", "HFPEF_VEHICLE", "HFPEF_EMPAGLIFLOZIN", "HFPEF_TYA018"
))]
setorder(manifest, phase3_group, animal_id)
sample_cols <- manifest$matrix_column
stopifnot(length(sample_cols) == 38L, all(sample_cols %in% names(counts_dt)))

count_matrix <- as.matrix(counts_dt[, ..sample_cols])
storage.mode(count_matrix) <- "double"
rownames(count_matrix) <- counts_dt$mouse_gene_symbol
stopifnot(all(is.finite(count_matrix)), all(count_matrix >= 0))

design <- model.matrix(~0 + phase3_group, data = manifest)
colnames(design) <- levels(manifest$phase3_group)
rownames(design) <- manifest$sample_id
stopifnot(qr(design)$rank == ncol(design))

y0 <- DGEList(counts = count_matrix, samples = data.frame(manifest), genes = rownames(count_matrix))
keep <- filterByExpr(y0, design = design)
y <- y0[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
v <- voom(y, design = design, plot = FALSE)
fit <- lmFit(v, design)

contrast_matrix <- makeContrasts(
  DISEASE_VEHICLE_VS_CONTROL = HFPEF_VEHICLE - CONTROL,
  EMPA_VS_VEHICLE = HFPEF_EMPAGLIFLOZIN - HFPEF_VEHICLE,
  TYA018_VS_VEHICLE = HFPEF_TYA018 - HFPEF_VEHICLE,
  EMPA_VS_CONTROL = HFPEF_EMPAGLIFLOZIN - CONTROL,
  TYA018_VS_CONTROL = HFPEF_TYA018 - CONTROL,
  levels = design
)
fitc <- contrasts.fit(fit, contrast_matrix)
fitc <- eBayes(fitc, robust = TRUE)

full_gene_universe <- data.table(mouse_gene_symbol = counts_dt$mouse_gene_symbol)
for (contrast_name in colnames(contrast_matrix)) {
  tt <- topTable(fitc, coef = contrast_name, number = Inf, sort.by = "none")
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
  full <- merge(full_gene_universe, modelled, by = "mouse_gene_symbol", all.x = TRUE, sort = FALSE)
  full[is.na(filter_pass), `:=`(filter_pass = FALSE, modelled_status = "FILTERED_OUT")]
  fwrite(full, file.path(out, "differential", paste0(contrast_name, "_genome_wide_limma_voom.tsv.gz")), sep = "\t")
}

expr <- data.table(mouse_gene_symbol = rownames(v$E))
expr <- cbind(expr, as.data.table(v$E))
setnames(expr, c("mouse_gene_symbol", manifest$sample_id))
fwrite(expr, file.path(out, "expression", "GSE245034_four_group_voom_logCPM.tsv.gz"), sep = "\t")

fwrite(data.table(sample_id = rownames(design), as.data.table(design)),
       file.path(out, "qc", "GSE245034_phase3_design_matrix.tsv"), sep = "\t")
fwrite(data.table(
  sample_id = manifest$sample_id,
  animal_id = manifest$animal_id,
  group = as.character(manifest$phase3_group),
  library_size = y$samples$lib.size,
  TMM_norm_factor = y$samples$norm.factors,
  effective_library_size = y$samples$lib.size * y$samples$norm.factors
), file.path(out, "qc", "GSE245034_phase3_TMM_factors.tsv"), sep = "\t")

allowed <- eligibility[treatment_eligibility %chin% c("TREATMENT_PRIMARY", "TREATMENT_SUPPORTING")]
allowed[, treatment_tier := fifelse(treatment_eligibility == "TREATMENT_PRIMARY", "PRIMARY", "SUPPORTING")]
core <- membership[module_id %chin% allowed$module_id & membership_type == "CORE"]
one <- ortholog[one_to_one_status == TRUE, .(human_gene_symbol, mouse_gene_symbol = mouse_gene_symbols)]
core_map <- merge(core[, .(module_id, human_gene_symbol = gene)], one, by = "human_gene_symbol", all = FALSE)
core_map <- core_map[mouse_gene_symbol %chin% rownames(v$E)]
fwrite(core_map, file.path(out, "qc", "phase3_allowed_mapped_modelled_core_genes.tsv"), sep = "\t")

seed_from_tag <- function(tag) {
  cps <- utf8ToInt(enc2utf8(tag))
  as.integer(30000 + sum(cps) %% 900000)
}

for (tier in c("PRIMARY", "SUPPORTING")) {
  tier_modules <- allowed[treatment_tier == tier, module_id]
  paths <- lapply(tier_modules, function(mid) unique(core_map[module_id == mid, mouse_gene_symbol]))
  names(paths) <- tier_modules
  for (contrast_name in colnames(contrast_matrix)) {
    ranks <- fitc$t[, contrast_name]
    names(ranks) <- rownames(fitc$t)
    ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
    set.seed(seed_from_tag(paste(tier, contrast_name, sep = "|")))
    fg <- as.data.table(fgseaMultilevel(
      pathways = paths, stats = ranks, minSize = 10, maxSize = 1000,
      eps = 0, scoreType = "std", nproc = 1
    ))
    if (nrow(fg)) {
      fg[, leading_edge_mouse_genes := vapply(leadingEdge, paste, collapse = ";", character(1))]
      fg[, leadingEdge := NULL]
      setnames(fg, "pathway", "module_id")
    }
    all_modules <- data.table(module_id = tier_modules)
    fg <- merge(all_modules, fg, by = "module_id", all.x = TRUE, sort = FALSE)
    fg[, `:=`(treatment_tier = tier, contrast = contrast_name,
              seed = seed_from_tag(paste(tier, contrast_name, sep = "|")))]
    fwrite(fg, file.path(out, "enrichment", paste0(tier, "_", contrast_name, "_fgsea.tsv")), sep = "\t")
  }
}

summary <- list(
  formal_treatment_effect_fitted = TRUE,
  hEHT_accessed = FALSE,
  samples = nrow(manifest),
  group_counts = as.list(table(manifest$phase3_group)),
  genes_total = nrow(count_matrix),
  genes_modelled = sum(keep),
  design = "~0 + group",
  design_rank = qr(design)$rank,
  residual_df = fitc$df.residual[1],
  fixed_contrasts = colnames(contrast_matrix),
  treatment_primary_modules = allowed[treatment_tier == "PRIMARY", .N],
  treatment_supporting_modules = allowed[treatment_tier == "SUPPORTING", .N],
  package_versions = list(
    R = R.version.string,
    edgeR = as.character(packageVersion("edgeR")),
    limma = as.character(packageVersion("limma")),
    fgsea = as.character(packageVersion("fgsea"))
  )
)
write_json(summary, file.path(out, "phase3_treatment_model_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat(toJSON(summary, pretty = TRUE, auto_unbox = TRUE), "\n")
