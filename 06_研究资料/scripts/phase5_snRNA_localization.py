from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
from pathlib import Path

os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(__file__).resolve().parents[1] / "results" / "phase5" / "numba_cache"))

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import PCA
import numba

# The bundled Windows runtime has no Numba source locator for site-packages.
# Disable decorator caching without changing UMAP's numerical implementation.
_numba_njit = numba.njit
_numba_vectorize = numba.vectorize
_numba_guvectorize = numba.guvectorize
def _njit_no_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _numba_njit(*args, **kwargs)
def _vectorize_no_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _numba_vectorize(*args, **kwargs)
def _guvectorize_no_cache(*args, **kwargs):
    kwargs["cache"] = False
    return _numba_guvectorize(*args, **kwargs)
numba.njit = _njit_no_cache
numba.vectorize = _vectorize_no_cache
numba.guvectorize = _guvectorize_no_cache
import umap


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE249412"
RES = ROOT / "results" / "phase5"
META = ROOT / "metadata"
SEED = 20260825
RNG = np.random.default_rng(SEED)

SAMPLES = [
    ("GSM7946897", "V2501", "CONTROL", "Vehicle"),
    ("GSM7946898", "V2507", "CONTROL", "Vehicle"),
    ("GSM7946899", "V2521", "HFPEF_VEHICLE", "Vehicle"),
    ("GSM7946900", "V2523", "HFPEF_VEHICLE", "Vehicle"),
    ("GSM7946901", "V2547", "HFPEF_TYA018", "TYA-018"),
    ("GSM7946902", "V2548", "HFPEF_TYA018", "TYA-018"),
    ("GSM7946903", "V2561", "HFPEF_EMPAGLIFLOZIN", "Empagliflozin"),
    ("GSM7946904", "V2562", "HFPEF_EMPAGLIFLOZIN", "Empagliflozin"),
]

MODULE_ID = "HFPM_CM_DOWN_014"
MODULE_LABEL = "Mitochondrial complex I biogenesis and respiration"
MODULE_GENES = [
    "Ecsit", "Hspa9", "mt-Nd1", "mt-Nd2", "Ndufa1", "Ndufa10",
    "Ndufa13", "Ndufa2", "Ndufa5", "Ndufaf2", "Ndufaf4", "Ndufaf7",
    "Ndufb2", "Ndufb8", "Ndufs2", "Ndufs5", "Ndufs6", "Ndufs8",
    "Oxa1l", "Timmdc1",
]

MARKERS = {
    "Cardiomyocyte": ["Tnnt2", "Ryr2", "Myh6", "Myh7", "Ttn", "Actc1"],
    "Fibroblast": ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Pdgfra"],
    "Endothelial": ["Pecam1", "Cdh5", "Emcn", "Kdr", "Klf2"],
    "Pericyte": ["Rgs5", "Pdgfrb", "Cspg4", "Des", "Abcc9"],
    "Vascular_smooth_muscle": ["Acta2", "Tagln", "Myh11", "Cnn1"],
    "Myeloid_immune": ["Ptprc", "Lyz2", "C1qa", "C1qb", "C1qc", "Adgre1"],
    "Lymphoid_immune": ["Ptprc", "Cd3d", "Cd3e", "Nkg7", "Cd79a", "Ms4a1"],
    "Mesothelial_epicardial": ["Wt1", "Tbx18", "Upk3b", "Msln"],
    "Neural_glial": ["Plp1", "S100b", "Sox10", "Slc1a3"],
    "Adipocyte": ["Adipoq", "Plin1", "Lpl", "Cidec"],
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def decode(x):
    return np.asarray(x).astype("U")


def read_10x_h5(path: Path):
    with h5py.File(path, "r") as h:
        g = h["matrix"]
        shape = tuple(int(v) for v in g["shape"][:])
        data = g["data"][:]
        indices = g["indices"][:]
        indptr = g["indptr"][:]
        names = decode(g["features/name"][:])
        ids = decode(g["features/id"][:])
        barcodes = decode(g["barcodes"][:])
        matrix = sparse.csc_matrix((data, indices, indptr), shape=shape).T.tocsr()
    return matrix, names, ids, barcodes, data.dtype


def sparse_mean_var(x: sparse.csr_matrix):
    mean = np.asarray(x.mean(axis=0)).ravel()
    mean2 = np.asarray(x.power(2).mean(axis=0)).ravel()
    return mean, np.maximum(mean2 - mean * mean, 0)


def direction_state(value: float, expected_sign: int) -> str:
    if not np.isfinite(value) or abs(value) < 0.20:
        return "WEAK"
    return "MATCH" if np.sign(value) == expected_sign else "OPPOSITE"


def main():
    for d in [RES / "preflight", RES / "qc", RES / "atlas", RES / "projection", RES / "figure_source"]:
        d.mkdir(parents=True, exist_ok=True)

    matrices, obs_parts, audits, manifests = [], [], [], []
    gene_names = gene_ids = None

    for gsm, animal, group, treatment in SAMPLES:
        path = RAW / f"{gsm}_{animal}_filtered_feature_bc_matrix.h5"
        x, names, ids, barcodes, dtype = read_10x_h5(path)
        if gene_names is None:
            gene_names, gene_ids = names, ids
        if not np.array_equal(gene_names, names) or not np.array_equal(gene_ids, ids):
            raise RuntimeError(f"Feature order differs in {path.name}")
        if x.data.size and (not np.issubdtype(x.data.dtype, np.integer) or x.data.min() < 0):
            raise RuntimeError(f"Counts are not non-negative integers in {path.name}")

        total = np.asarray(x.sum(axis=1)).ravel()
        ngene = np.asarray((x > 0).sum(axis=1)).ravel()
        mtmask = np.char.startswith(names, "mt-")
        mt = np.asarray(x[:, mtmask].sum(axis=1)).ravel()
        pctmt = np.divide(mt, total, out=np.zeros_like(mt, dtype=float), where=total > 0) * 100
        upper = float(total.mean() + 3 * total.std(ddof=0))
        pass_source_qc = (ngene >= 250) & (total >= 1000) & (pctmt < 10) & (total <= upper)

        matrices.append(x[pass_source_qc])
        obs_parts.append(pd.DataFrame({
            "nucleus_id": [f"{animal}_{b}" for b in barcodes[pass_source_qc]],
            "barcode": barcodes[pass_source_qc], "geo_accession": gsm,
            "animal_id": animal, "group": group, "treatment": treatment,
            "total_counts": total[pass_source_qc].astype(int),
            "n_genes": ngene[pass_source_qc].astype(int), "pct_mito": pctmt[pass_source_qc],
            "sample_umi_upper": upper,
        }))
        audits.append({
            "geo_accession": gsm, "animal_id": animal, "file": path.name,
            "file_size_bytes": path.stat().st_size, "sha256": sha256(path),
            "h5_open": True, "shape_features": x.shape[1], "shape_barcodes": x.shape[0],
            "count_dtype": str(dtype), "integer_nonnegative": True,
            "n_before_qc": x.shape[0], "n_after_source_qc": int(pass_source_qc.sum()),
            "sample_umi_upper_mean_plus_3sd": upper,
        })
        manifests.append({
            "dataset": "GSE249412", "geo_accession": gsm, "animal_id": animal,
            "group": group, "treatment": treatment, "sex": "male",
            "tissue": "left_ventricle", "biological_replicate": "animal",
            "relationship_to_GSE245034": "MATCHED_ORTHOGONAL",
            "independent_validation": False, "n_animals_in_group": 2,
            "input_file": path.name, "file_size_bytes": path.stat().st_size,
            "sha256": sha256(path), "input_type": "filtered_feature_bc_matrix.h5",
            "molecule_info_accessed": False, "FASTQ_SRA_accessed": False,
        })

    x = sparse.vstack(matrices, format="csr")
    obs = pd.concat(obs_parts, ignore_index=True)
    np.testing.assert_equal(x.shape[0], len(obs))

    detected = np.asarray((x > 0).sum(axis=0)).ravel()
    gene_keep = detected >= 3
    x = x[:, gene_keep].tocsr()
    genes = gene_names[gene_keep]
    gene_ids_kept = gene_ids[gene_keep]
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    # Normalize and log-transform without changing raw x.
    sf = np.divide(1000.0, obs.total_counts.to_numpy(), out=np.zeros(len(obs)), where=obs.total_counts.to_numpy() > 0)
    xlog = sparse.diags(sf).dot(x).tocsr()
    xlog.data = np.log1p(xlog.data).astype(np.float32)

    # Fixed marker scores, entirely independent of module effects and condition.
    marker_genes = sorted(set(g for panel in MARKERS.values() for g in panel if g in gene_to_idx))
    marker_mat = xlog[:, [gene_to_idx[g] for g in marker_genes]].toarray().astype(np.float32)
    mm = marker_mat.mean(axis=0)
    ms = marker_mat.std(axis=0)
    marker_z = (marker_mat - mm) / np.where(ms > 0, ms, 1)
    marker_pos = {g: i for i, g in enumerate(marker_genes)}
    lineage_scores = {}
    for label, panel in MARKERS.items():
        present = [g for g in panel if g in marker_pos]
        lineage_scores[label] = marker_z[:, [marker_pos[g] for g in present]].mean(axis=1) if present else np.full(len(obs), np.nan)
    lineage_df = pd.DataFrame(lineage_scores)

    # Result-independent HVG selection; frozen module is excluded from atlas construction.
    mean, var = sparse_mean_var(xlog)
    dispersion = np.divide(var, mean + 1e-8)
    eligible_hvg = np.array([g not in set(MODULE_GENES) for g in genes])
    hvg_idx = np.where(eligible_hvg)[0][np.argsort(dispersion[eligible_hvg])[-2000:]]
    dense = xlog[:, hvg_idx].toarray().astype(np.float32)
    cov = np.column_stack([
        np.ones(len(obs)),
        stats.zscore(np.log1p(obs.total_counts.to_numpy())),
        stats.zscore(obs.pct_mito.to_numpy()),
    ]).astype(np.float32)
    beta = np.linalg.pinv(cov).dot(dense)
    dense = dense - cov.dot(beta)
    dense -= dense.mean(axis=0)
    sd = dense.std(axis=0)
    dense /= np.where(sd > 0, sd, 1)
    np.clip(dense, -10, 10, out=dense)

    pca = PCA(n_components=30, svd_solver="randomized", random_state=SEED)
    pcs = pca.fit_transform(dense).astype(np.float32)
    km = MiniBatchKMeans(n_clusters=18, random_state=SEED, n_init=20, batch_size=4096)
    clusters = km.fit_predict(pcs)
    emb = umap.UMAP(n_neighbors=20, n_components=2, min_dist=0.3, metric="cosine", random_state=SEED, n_jobs=1).fit_transform(pcs)
    obs["cluster"] = clusters.astype(str)
    obs["umap_1"], obs["umap_2"] = emb[:, 0], emb[:, 1]

    # Cluster marker annotation.
    cluster_rows = []
    cluster_label = {}
    for cl in sorted(np.unique(clusters)):
        sel = clusters == cl
        scores = lineage_df.loc[sel].mean().sort_values(ascending=False)
        top, second = scores.index[0], scores.index[1]
        topv, secondv = float(scores.iloc[0]), float(scores.iloc[1])
        label = top if topv >= 0.25 and (topv - secondv) >= 0.15 else "Other_ambiguous"
        cluster_label[str(cl)] = label
        row = {
            "cluster": str(cl), "cell_type": label, "n_nuclei_pre_doublet": int(sel.sum()),
            "winning_marker_score": topv, "runner_up_cell_type": second,
            "runner_up_marker_score": secondv, "winner_margin": topv - secondv,
            "marker_basis": ";".join(MARKERS.get(label, [])) if label in MARKERS else "fixed_panels_ambiguous",
            "annotation_source": "TRANSPARENT_FIXED_MARKER_REANNOTATION",
            "manual_override": False, "override_reason": "NONE",
        }
        for ct in MARKERS:
            row[f"score_{ct}"] = float(scores[ct])
        cluster_rows.append(row)
    obs["cell_type_pre_doublet"] = obs.cluster.map(cluster_label)

    # Conservative cross-lineage doublet review.
    arr = lineage_df.to_numpy()
    order = np.sort(arr, axis=1)
    high1, high2 = order[:, -1], order[:, -2]
    putative = (high1 >= 0.75) & (high2 >= 0.75) & ((high1 - high2) <= 0.25)
    obs["putative_cross_lineage_doublet"] = putative
    obs["formal_retained"] = ~putative
    obs["cell_type"] = np.where(putative, "Putative_doublet", obs.cell_type_pre_doublet)

    # Update annotation contribution fields after doublet review.
    annotation = pd.DataFrame(cluster_rows)
    contrib_rows = []
    for cl in annotation.cluster:
        sub = obs[(obs.cluster == cl) & obs.formal_retained]
        counts = sub.animal_id.value_counts()
        groups = sub.group.value_counts()
        total = len(sub)
        contrib_rows.append({
            "cluster": cl, "n_nuclei_retained": total,
            "animal_contribution": ";".join(f"{a}:{int(counts.get(a,0))}" for _, a, _, _ in SAMPLES),
            "group_contribution": ";".join(f"{g}:{int(groups.get(g,0))}" for g in ["CONTROL","HFPEF_VEHICLE","HFPEF_EMPAGLIFLOZIN","HFPEF_TYA018"]),
            "max_animal_fraction": float(counts.max() / total) if total else np.nan,
            "animal_dominance_status": "SINGLE_ANIMAL_DOMINATED" if total and counts.max()/total > 0.5 else "NOT_DOMINATED",
            "n_putative_doublets_removed": int(((obs.cluster == cl) & ~obs.formal_retained).sum()),
        })
    annotation = annotation.merge(pd.DataFrame(contrib_rows), on="cluster", how="left")

    # Frozen per-nucleus display-only score.
    measured_module = [g for g in MODULE_GENES if g in gene_to_idx]
    module_mat = xlog[:, [gene_to_idx[g] for g in measured_module]].toarray().astype(np.float32)
    mz = (module_mat - module_mat.mean(axis=0)) / np.where(module_mat.std(axis=0) > 0, module_mat.std(axis=0), 1)
    obs["module_score_display_human_oriented"] = -mz.mean(axis=1)

    # Animal x cell-type pseudobulk and fixed module scores.
    valid_celltypes = sorted(ct for ct in obs.loc[obs.formal_retained, "cell_type"].unique() if ct not in ["Other_ambiguous", "Putative_doublet"])
    pb_rows, score_rows = [], []
    frozen_idx = [gene_to_idx[g] for g in measured_module]
    for ct in valid_celltypes:
        ct_score_rows = []
        for gsm, animal, group, treatment in SAMPLES:
            sel = (obs.formal_retained.to_numpy()) & (obs.cell_type.to_numpy() == ct) & (obs.animal_id.to_numpy() == animal)
            counts = np.asarray(x[sel][:, frozen_idx].sum(axis=0)).ravel() if sel.any() else np.zeros(len(frozen_idx))
            total_counts = float(x[sel].sum()) if sel.any() else 0.0
            logcpm = np.log1p(counts / total_counts * 1e6) if total_counts > 0 else np.full(len(frozen_idx), np.nan)
            row = {"cell_type": ct, "geo_accession": gsm, "animal_id": animal, "group": group,
                   "treatment": treatment, "n_nuclei": int(sel.sum()), "pseudobulk_total_counts": int(total_counts)}
            row.update({f"logCPM_{g}": v for g, v in zip(measured_module, logcpm)})
            ct_score_rows.append(row)
        cdf = pd.DataFrame(ct_score_rows)
        vals = cdf[[f"logCPM_{g}" for g in measured_module]].to_numpy(float)
        gene_all_nonzero = np.isfinite(vals).all(axis=0) & (vals > 0).all(axis=0)
        z = np.full_like(vals, np.nan)
        for j in range(vals.shape[1]):
            if gene_all_nonzero[j] and np.std(vals[:, j]) > 0:
                z[:, j] = (vals[:, j] - np.mean(vals[:, j])) / np.std(vals[:, j])
        cdf["n_frozen_genes_nonzero_all_animals"] = int(gene_all_nonzero.sum())
        cdf["snRNA_module_score_human_oriented"] = -np.nanmean(z, axis=1) if gene_all_nonzero.any() else np.nan
        score_rows.append(cdf)
    scores = pd.concat(score_rows, ignore_index=True) if score_rows else pd.DataFrame()

    # Frozen localization classes.
    loc_rows = []
    for ct in valid_celltypes:
        sub = scores[scores.cell_type == ct].copy()
        n_by_animal = sub.set_index("animal_id").n_nuclei
        total_n = int(n_by_animal.sum())
        maxfrac = float(n_by_animal.max() / total_n) if total_n else np.nan
        coverage = int(sub.n_frozen_genes_nonzero_all_animals.iloc[0])
        evaluable = len(sub) == 8 and (n_by_animal >= 20).all() and total_n >= 160 and coverage >= 12 and maxfrac <= 0.5
        means = sub.groupby("group").snRNA_module_score_human_oriented.mean()
        disease = float(means.get("HFPEF_VEHICLE", np.nan) - means.get("CONTROL", np.nan))
        empa = float(means.get("HFPEF_EMPAGLIFLOZIN", np.nan) - means.get("HFPEF_VEHICLE", np.nan))
        tya = float(means.get("HFPEF_TYA018", np.nan) - means.get("HFPEF_VEHICLE", np.nan))
        states = [direction_state(disease, 1), direction_state(empa, -1), direction_state(tya, -1)]
        nm, no = states.count("MATCH"), states.count("OPPOSITE")
        if not evaluable or all(s == "WEAK" for s in states):
            status = "NOT_EVALUABLE"
        elif nm == 3:
            status = "CELLULAR_CONCORDANT"
        elif no >= 2:
            status = "CELLULAR_DISCORDANT"
        else:
            status = "PARTIAL_LOCALIZATION"
        loc_rows.append({
            "module_id": MODULE_ID, "module_label": MODULE_LABEL, "cell_type": ct,
            "relationship": "MATCHED_ORTHOGONAL", "biological_replicate": "animal",
            "n_animals_total": 8, "n_animals_per_group": 2, "n_nuclei_total": total_n,
            "minimum_nuclei_per_animal": int(n_by_animal.min()), "max_animal_fraction": maxfrac,
            "n_frozen_genes": 20, "n_frozen_genes_nonzero_all_animals": coverage,
            "coverage_gate_pass": evaluable, "disease_contrast": disease,
            "disease_state": states[0], "empagliflozin_contrast": empa,
            "empagliflozin_state": states[1], "TYA018_contrast": tya,
            "TYA018_state": states[2], "n_direction_matches": nm,
            "n_direction_opposites": no, "localization_class": status,
            "threshold_lock": "HFpEF_phase5_method_implementation_lock_v1",
        })
    localization = pd.DataFrame(loc_rows)

    # Same-animal bulk ↔ snRNA concordance.
    bulk = pd.read_csv(ROOT / "results" / "phase3" / "projection" / "phase3_animal_module_scores_v1.tsv.gz", sep="\t")
    bulk = bulk[(bulk.module_id == MODULE_ID) & bulk.animal_id.isin([s[1] for s in SAMPLES])][["animal_id", "human_oriented_module_score"]]
    bulk = bulk.rename(columns={"human_oriented_module_score": "bulk_human_oriented_module_score"})
    conc_rows = []
    for ct in valid_celltypes:
        paired = scores[scores.cell_type == ct][["cell_type", "animal_id", "group", "snRNA_module_score_human_oriented"]].merge(bulk, on="animal_id", how="left")
        valid = paired[["snRNA_module_score_human_oriented", "bulk_human_oriented_module_score"]].notna().all(axis=1)
        pearson = stats.pearsonr(paired.loc[valid, "bulk_human_oriented_module_score"], paired.loc[valid, "snRNA_module_score_human_oriented"]).statistic if valid.sum() >= 3 else np.nan
        spearman = stats.spearmanr(paired.loc[valid, "bulk_human_oriented_module_score"], paired.loc[valid, "snRNA_module_score_human_oriented"]).statistic if valid.sum() >= 3 else np.nan
        lrow = localization[localization.cell_type == ct].iloc[0]
        supportive = bool(lrow.coverage_gate_pass and spearman >= 0.5 and lrow.n_direction_matches >= 2)
        conc_rows.append({
            "record_type": "SUMMARY", "module_id": MODULE_ID, "cell_type": ct,
            "animal_id": "ALL_8", "group": "ALL_GROUPS", "relationship": "MATCHED_ORTHOGONAL",
            "bulk_human_oriented_module_score": np.nan, "snRNA_module_score_human_oriented": np.nan,
            "pearson_r": pearson, "spearman_rho": spearman,
            "n_matched_animals": int(valid.sum()), "direction_matches": int(lrow.n_direction_matches),
            "descriptive_concordance_supportive": supportive,
            "causal_interpretation_permitted": False,
        })
        for row in paired.itertuples(index=False):
            conc_rows.append({
                "record_type": "ANIMAL_PAIR", "module_id": MODULE_ID, "cell_type": ct,
                "animal_id": row.animal_id, "group": row.group, "relationship": "MATCHED_ORTHOGONAL",
                "bulk_human_oriented_module_score": row.bulk_human_oriented_module_score,
                "snRNA_module_score_human_oriented": row.snRNA_module_score_human_oriented,
                "pearson_r": np.nan, "spearman_rho": np.nan, "n_matched_animals": 8,
                "direction_matches": int(lrow.n_direction_matches),
                "descriptive_concordance_supportive": supportive,
                "causal_interpretation_permitted": False,
            })
    concordance = pd.DataFrame(conc_rows)

    # Final verdict by the locked rule.
    summary = concordance[concordance.record_type == "SUMMARY"]
    supportive_ct = set(summary.loc[summary.descriptive_concordance_supportive, "cell_type"])
    strong_loc = set(localization.loc[localization.localization_class == "CELLULAR_CONCORDANT", "cell_type"])
    if supportive_ct & strong_loc:
        verdict = "SNRNA_LOCALIZATION_SUPPORTIVE"
    elif (localization.localization_class.isin(["PARTIAL_LOCALIZATION", "CELLULAR_CONCORDANT", "CELLULAR_DISCORDANT"])).any():
        verdict = "SNRNA_LOCALIZATION_MIXED"
    else:
        verdict = "SNRNA_LOCALIZATION_UNINFORMATIVE"

    pd.DataFrame(audits).to_csv(RES / "preflight" / "GSE249412_h5_integrity_v1.tsv", sep="\t", index=False)
    pd.DataFrame(manifests).to_csv(META / "HFpEF_snRNA_sample_manifest_v1.tsv", sep="\t", index=False)
    annotation.to_csv(META / "HFpEF_snRNA_cell_annotation_v1.tsv", sep="\t", index=False)
    localization.to_csv(META / "HFpEF_snRNA_module_localization_v1.tsv", sep="\t", index=False)
    concordance.to_csv(META / "HFpEF_bulk_snRNA_concordance_v1.tsv", sep="\t", index=False)
    scores.to_csv(RES / "projection" / "animal_celltype_module_scores_v1.tsv", sep="\t", index=False)
    pd.DataFrame({"gene_symbol": genes, "gene_id": gene_ids_kept, "detected_nuclei": detected[gene_keep], "is_hvg": np.isin(np.arange(len(genes)), hvg_idx), "is_frozen_module_gene": np.isin(genes, MODULE_GENES)}).to_csv(RES / "qc" / "gene_qc_v1.tsv.gz", sep="\t", index=False, compression="gzip")
    obs.to_csv(RES / "atlas" / "GSE249412_nucleus_metadata_v1.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame({"PC": np.arange(1,31), "variance_ratio": pca.explained_variance_ratio_}).to_csv(RES / "qc" / "pca_variance_v1.tsv", sep="\t", index=False)
    sample_qc = obs.groupby(["geo_accession","animal_id","group"], as_index=False).agg(n_after_source_qc=("nucleus_id","size"), n_putative_doublets=("putative_cross_lineage_doublet","sum"), n_formal_retained=("formal_retained","sum"), median_umi=("total_counts","median"), median_genes=("n_genes","median"), median_pct_mito=("pct_mito","median"))
    sample_qc.to_csv(RES / "qc" / "sample_qc_v1.tsv", sep="\t", index=False)

    # Figure source tables.
    obs[["nucleus_id","animal_id","group","cell_type","cluster","formal_retained","umap_1","umap_2","module_score_display_human_oriented"]].to_csv(RES / "figure_source" / "Figure6A_C_atlas.tsv.gz", sep="\t", index=False, compression="gzip")
    comp = obs[obs.formal_retained].groupby(["cell_type","animal_id","group"], as_index=False).size().rename(columns={"size":"n_nuclei"})
    comp.to_csv(RES / "figure_source" / "Figure6B_composition.tsv", sep="\t", index=False)
    scores.to_csv(RES / "figure_source" / "Figure6D_animal_celltype_scores.tsv", sep="\t", index=False)
    concordance.to_csv(RES / "figure_source" / "Figure6E_bulk_snRNA_concordance.tsv", sep="\t", index=False)

    with (RES / "phase5_run_summary_v1.json").open("w", encoding="utf-8") as fh:
        json.dump({
            "verdict": verdict, "relationship": "MATCHED_ORTHOGONAL",
            "n_animals": 8, "n_animals_per_group": 2,
            "n_nuclei_after_source_qc": int(len(obs)),
            "n_nuclei_formal_retained": int(obs.formal_retained.sum()),
            "n_measured_frozen_genes": len(measured_module),
            "cell_type_class_counts": localization.localization_class.value_counts().to_dict(),
            "supportive_cell_types": sorted(supportive_ct & strong_loc),
            "formal_module": MODULE_ID, "other_modules_accessed": False,
        }, fh, indent=2)

    print(json.dumps({"verdict": verdict, "n_qc": len(obs), "n_retained": int(obs.formal_retained.sum()), "classes": localization[["cell_type","localization_class"]].to_dict("records")}, indent=2))


if __name__ == "__main__":
    main()
