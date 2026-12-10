#!/usr/bin/env python3
"""Compute frozen Phase 3 module scores, restoration indices and classifications."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/phase3"
(OUT / "projection").mkdir(parents=True, exist_ok=True)
(OUT / "figure_source").mkdir(parents=True, exist_ok=True)

N_BOOT = 2000
GROUPS = ["CONTROL", "HFPEF_VEHICLE", "HFPEF_EMPAGLIFLOZIN", "HFPEF_TYA018"]
DRUGS = {
    "EMPAGLIFLOZIN": ("HFPEF_EMPAGLIFLOZIN", "EMPA_VS_VEHICLE", "EMPA_VS_CONTROL"),
    "TYA018": ("HFPEF_TYA018", "TYA018_VS_VEHICLE", "TYA018_VS_CONTROL"),
}
CONTRAST_GROUPS = {
    "DISEASE_VEHICLE_VS_CONTROL": ("HFPEF_VEHICLE", "CONTROL"),
    "EMPA_VS_VEHICLE": ("HFPEF_EMPAGLIFLOZIN", "HFPEF_VEHICLE"),
    "TYA018_VS_VEHICLE": ("HFPEF_TYA018", "HFPEF_VEHICLE"),
    "EMPA_VS_CONTROL": ("HFPEF_EMPAGLIFLOZIN", "CONTROL"),
    "TYA018_VS_CONTROL": ("HFPEF_TYA018", "CONTROL"),
}


def seed(tag: str) -> int:
    return int(hashlib.sha256(tag.encode()).hexdigest()[:8], 16)


def bh(values: pd.Series) -> pd.Series:
    x = values.to_numpy(float)
    out = np.full(len(x), np.nan)
    good = np.isfinite(x)
    if not good.any():
        return pd.Series(out, index=values.index)
    idx = np.where(good)[0]
    order = idx[np.argsort(x[good])]
    ranked = x[order] * len(order) / np.arange(1, len(order) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out[order] = np.minimum(ranked, 1)
    return pd.Series(out, index=values.index)


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    # a minus b
    n1, n0 = len(a), len(b)
    pooled = np.sqrt(((n1 - 1) * np.var(a, ddof=1) + (n0 - 1) * np.var(b, ddof=1)) / (n1 + n0 - 2))
    if not np.isfinite(pooled) or pooled == 0:
        return np.nan
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return correction * (np.mean(a) - np.mean(b)) / pooled


def percentile_ci(values: list[float]) -> tuple[float, float]:
    x = np.asarray(values, float)
    x = x[np.isfinite(x)]
    return (float(np.quantile(x, 0.025)), float(np.quantile(x, 0.975))) if len(x) else (np.nan, np.nan)


manifest = pd.read_csv(ROOT / "metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv", sep="\t")
expr = pd.read_csv(OUT / "expression/GSE245034_four_group_voom_logCPM.tsv.gz", sep="\t").set_index("mouse_gene_symbol")
elig = pd.read_csv(ROOT / "metadata/HFpEF_phase3_treatment_eligibility_v1.tsv", sep="\t")
allowed = elig.loc[elig["treatment_eligibility"].isin(["TREATMENT_PRIMARY", "TREATMENT_SUPPORTING"])].copy()
allowed["treatment_tier"] = np.where(allowed["treatment_eligibility"].eq("TREATMENT_PRIMARY"), "PRIMARY", "SUPPORTING")
core_map = pd.read_csv(OUT / "qc/phase3_allowed_mapped_modelled_core_genes.tsv", sep="\t")
display = pd.read_csv(ROOT / "metadata/HFpEF_module_display_labels_v1.tsv", sep="\t")
consensus = pd.read_csv(ROOT / "metadata/HFpEF_cross_model_consensus_v1.tsv", sep="\t")

sample_ids = manifest["sample_id"].tolist()
expr = expr[sample_ids]
groups = manifest.set_index("sample_id")["phase3_group"]

score_rows: list[dict] = []
score_vectors: dict[str, np.ndarray] = {}
raw_vectors: dict[str, np.ndarray] = {}
module_genes: dict[str, list[str]] = {}
for row in allowed.itertuples(index=False):
    genes = sorted(core_map.loc[core_map["module_id"].eq(row.module_id), "mouse_gene_symbol"].dropna().unique())
    module_genes[row.module_id] = genes
    mat = expr.loc[genes].to_numpy(float)
    raw = np.mean(mat, axis=0)
    gene_sd = np.std(mat, axis=1, ddof=1)
    good = gene_sd > 0
    zmat = (mat[good] - np.mean(mat[good], axis=1, keepdims=True)) / gene_sd[good, None]
    standardized = np.mean(zmat, axis=0)
    direction_sign = 1 if row.human_direction == "UP" else -1
    oriented = standardized * direction_sign
    raw_vectors[row.module_id] = raw
    score_vectors[row.module_id] = oriented
    for i, sid in enumerate(sample_ids):
        score_rows.append(
            {
                "module_id": row.module_id,
                "treatment_tier": row.treatment_tier,
                "sample_id": sid,
                "animal_id": manifest.loc[manifest["sample_id"].eq(sid), "animal_id"].iloc[0],
                "group": groups[sid],
                "n_mapped_modelled_core_genes": len(genes),
                "raw_module_score": raw[i],
                "standardized_module_score": standardized[i],
                "human_oriented_module_score": oriented[i],
            }
        )
scores = pd.DataFrame(score_rows)
scores.to_csv(OUT / "projection/phase3_animal_module_scores_v1.tsv.gz", sep="\t", index=False, compression="gzip")

# Four-group pooled-residual OLS score contrasts plus pairwise standardized effects.
effect_rows: list[dict] = []
for row in allowed.itertuples(index=False):
    y = score_vectors[row.module_id]
    raw = raw_vectors[row.module_id]
    residual_ss = 0.0
    for group in GROUPS:
        vals = y[groups.to_numpy() == group]
        residual_ss += float(np.sum((vals - vals.mean()) ** 2))
    mse = residual_ss / (len(y) - len(GROUPS))
    for contrast, (ga, gb) in CONTRAST_GROUPS.items():
        mask_a = groups.to_numpy() == ga
        mask_b = groups.to_numpy() == gb
        a, b = y[mask_a], y[mask_b]
        raw_a, raw_b = raw[mask_a], raw[mask_b]
        diff = float(a.mean() - b.mean())
        se = float(np.sqrt(mse * (1 / len(a) + 1 / len(b))))
        t = diff / se if se > 0 else np.nan
        p = float(2 * stats.t.sf(abs(t), df=len(y) - len(GROUPS))) if np.isfinite(t) else np.nan
        g = hedges_g(a, b)
        rng = np.random.default_rng(seed(f"score|{row.module_id}|{contrast}"))
        boot_diff, boot_g = [], []
        for _ in range(N_BOOT):
            aa = rng.choice(a, len(a), replace=True)
            bb = rng.choice(b, len(b), replace=True)
            boot_diff.append(float(aa.mean() - bb.mean()))
            boot_g.append(hedges_g(aa, bb))
        diff_lo, diff_hi = percentile_ci(boot_diff)
        g_lo, g_hi = percentile_ci(boot_g)
        effect_rows.append(
            {
                "module_id": row.module_id,
                "treatment_tier": row.treatment_tier,
                "contrast": contrast,
                "group_a": ga,
                "group_b": gb,
                "n_a": len(a),
                "n_b": len(b),
                "n_mapped_modelled_core_genes": len(module_genes[row.module_id]),
                "raw_score_mean_difference": float(raw_a.mean() - raw_b.mean()),
                "human_oriented_score_mean_difference": diff,
                "score_mean_difference_ci_low": diff_lo,
                "score_mean_difference_ci_high": diff_hi,
                "score_standard_error_four_group_ols": se,
                "score_t_four_group_ols": t,
                "score_p": p,
                "score_hedges_g": g,
                "score_hedges_g_ci_low": g_lo,
                "score_hedges_g_ci_high": g_hi,
                "bootstrap_resamples": N_BOOT,
            }
        )
effects = pd.DataFrame(effect_rows)
effects["score_fdr"] = effects.groupby(["treatment_tier", "contrast"], group_keys=False)["score_p"].apply(bh)
effects.to_csv(OUT / "projection/phase3_module_score_contrasts_v1.tsv", sep="\t", index=False)

# Read tiered enrichment results into one traceable table.
fg_parts = []
for tier in ["PRIMARY", "SUPPORTING"]:
    for contrast in CONTRAST_GROUPS:
        path = OUT / f"enrichment/{tier}_{contrast}_fgsea.tsv"
        d = pd.read_csv(path, sep="\t")
        d["treatment_tier"] = tier
        d["contrast"] = contrast
        fg_parts.append(d)
fg = pd.concat(fg_parts, ignore_index=True)
fg.to_csv(OUT / "projection/phase3_complete_module_enrichment_v1.tsv.gz", sep="\t", index=False, compression="gzip")

# Complete core-gene trajectory table for all primary modules.
primary_ids = allowed.loc[allowed["treatment_tier"].eq("PRIMARY"), "module_id"].tolist()
trajectory_rows = []
for mid in primary_ids:
    genes = module_genes[mid]
    mat = expr.loc[genes]
    gene_z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1, ddof=1), axis=0)
    for gene in genes:
        for group in GROUPS:
            sids = groups.index[groups.eq(group)]
            trajectory_rows.append(
                {
                    "module_id": mid,
                    "mouse_gene_symbol": gene,
                    "group": group,
                    "n_animals": len(sids),
                    "mean_voom_logCPM": float(mat.loc[gene, sids].mean()),
                    "mean_gene_z": float(gene_z.loc[gene, sids].mean()),
                }
            )
trajectory = pd.DataFrame(trajectory_rows)
trajectory.to_csv(OUT / "projection/phase3_primary_core_gene_trajectories_v1.tsv.gz", sep="\t", index=False, compression="gzip")

# Assemble module × drug restoration evidence.
restoration_rows = []
for row in allowed.itertuples(index=False):
    mid = row.module_id
    sign = 1 if row.human_direction == "UP" else -1
    disease = effects[(effects.module_id == mid) & (effects.contrast == "DISEASE_VEHICLE_VS_CONTROL")].iloc[0]
    for drug, (drug_group, treat_contrast, residual_contrast) in DRUGS.items():
        treat = effects[(effects.module_id == mid) & (effects.contrast == treat_contrast)].iloc[0]
        residual = effects[(effects.module_id == mid) & (effects.contrast == residual_contrast)].iloc[0]
        disease_fg = fg[(fg.module_id == mid) & (fg.contrast == "DISEASE_VEHICLE_VS_CONTROL")].iloc[0]
        treat_fg = fg[(fg.module_id == mid) & (fg.contrast == treat_contrast)].iloc[0]
        residual_fg = fg[(fg.module_id == mid) & (fg.contrast == residual_contrast)].iloc[0]
        c = score_vectors[mid][groups.to_numpy() == "CONTROL"]
        v = score_vectors[mid][groups.to_numpy() == "HFPEF_VEHICLE"]
        tr = score_vectors[mid][groups.to_numpy() == drug_group]
        denom = abs(v.mean() - c.mean())
        ri = 1 - abs(tr.mean() - c.mean()) / denom if denom > 0 else np.nan
        rng = np.random.default_rng(seed(f"ri|{mid}|{drug}"))
        ri_boot = []
        for _ in range(N_BOOT):
            cb = rng.choice(c, len(c), replace=True)
            vb = rng.choice(v, len(v), replace=True)
            tb = rng.choice(tr, len(tr), replace=True)
            db = abs(vb.mean() - cb.mean())
            if db > 1e-12:
                ri_boot.append(1 - abs(tb.mean() - cb.mean()) / db)
        ri_lo, ri_hi = percentile_ci(ri_boot)

        diff_table = pd.read_csv(OUT / f"differential/{treat_contrast}_genome_wide_limma_voom.tsv.gz", sep="\t")
        diff_core = diff_table.loc[diff_table["mouse_gene_symbol"].isin(module_genes[mid]) & diff_table["filter_pass"].eq(True)]
        reversal_fraction = float(((diff_core["log2FC"] * sign) < 0).mean()) if len(diff_core) else np.nan
        treatment_oriented_nes = float(treat_fg["NES"] * sign) if pd.notna(treat_fg.get("NES")) else np.nan
        disease_oriented_nes = float(disease_fg["NES"] * sign) if pd.notna(disease_fg.get("NES")) else np.nan
        residual_oriented_nes = float(residual_fg["NES"] * sign) if pd.notna(residual_fg.get("NES")) else np.nan

        gate = (
            len(module_genes[mid]) >= 15
            and np.isfinite(disease["human_oriented_score_mean_difference"])
            and disease["human_oriented_score_mean_difference"] >= 0.20
            and abs(disease["score_hedges_g"]) >= 0.50
            and np.isfinite(treatment_oriented_nes)
        )
        if not gate:
            classification = "MODEL_NOT_CONSERVED"
        elif (
            treat["human_oriented_score_mean_difference"] < 0
            and treat["score_hedges_g"] <= -0.50
            and treat["score_hedges_g_ci_high"] < 0
            and treatment_oriented_nes < 0
            and treat_fg["padj"] <= 0.25
            and reversal_fraction >= 0.55
            and ri >= 0.30
            and ri_lo > 0
        ):
            classification = "REVERSED"
        elif (
            treat["human_oriented_score_mean_difference"] > 0
            and treat["score_hedges_g"] >= 0.50
            and treat["score_hedges_g_ci_low"] > 0
            and treatment_oriented_nes > 0
            and treat_fg["padj"] <= 0.25
            and ri <= -0.25
        ):
            classification = "DISCORDANT"
        else:
            classification = "PERSISTENT"

        restoration_rows.append(
            {
                "module_id": mid,
                "module_projection_tier": row.module_projection_tier,
                "treatment_tier": row.treatment_tier,
                "cell_type": row.cell_type,
                "human_direction": row.human_direction,
                "original_anchor": row.human_readable_label,
                "drug": drug,
                "n_control": len(c),
                "n_vehicle": len(v),
                "n_treated": len(tr),
                "n_mapped_modelled_core_genes": len(module_genes[mid]),
                "phase2_gse245034_fidelity": row.GSE245034_fidelity_classification,
                "phase2_cross_model_consensus": row.cross_model_consensus,
                "disease_score_difference_oriented": disease["human_oriented_score_mean_difference"],
                "disease_score_ci_low": disease["score_mean_difference_ci_low"],
                "disease_score_ci_high": disease["score_mean_difference_ci_high"],
                "disease_score_hedges_g": disease["score_hedges_g"],
                "disease_score_p": disease["score_p"],
                "disease_score_fdr": disease["score_fdr"],
                "disease_enrichment_NES": disease_fg.get("NES", np.nan),
                "disease_enrichment_oriented_NES": disease_oriented_nes,
                "disease_enrichment_p": disease_fg.get("pval", np.nan),
                "disease_enrichment_fdr": disease_fg.get("padj", np.nan),
                "treatment_score_difference_raw": treat["raw_score_mean_difference"],
                "treatment_score_difference_oriented": treat["human_oriented_score_mean_difference"],
                "treatment_score_ci_low": treat["score_mean_difference_ci_low"],
                "treatment_score_ci_high": treat["score_mean_difference_ci_high"],
                "treatment_score_hedges_g": treat["score_hedges_g"],
                "treatment_score_hedges_g_ci_low": treat["score_hedges_g_ci_low"],
                "treatment_score_hedges_g_ci_high": treat["score_hedges_g_ci_high"],
                "treatment_score_p": treat["score_p"],
                "treatment_score_fdr": treat["score_fdr"],
                "treatment_enrichment_NES": treat_fg.get("NES", np.nan),
                "treatment_enrichment_oriented_NES": treatment_oriented_nes,
                "treatment_enrichment_p": treat_fg.get("pval", np.nan),
                "treatment_enrichment_fdr": treat_fg.get("padj", np.nan),
                "treatment_enrichment_log2err": treat_fg.get("log2err", np.nan),
                "core_gene_reversal_fraction": reversal_fraction,
                "treated_control_residual_score_oriented": residual["human_oriented_score_mean_difference"],
                "treated_control_residual_score_ci_low": residual["score_mean_difference_ci_low"],
                "treated_control_residual_score_ci_high": residual["score_mean_difference_ci_high"],
                "treated_control_residual_score_hedges_g": residual["score_hedges_g"],
                "treated_control_residual_score_p": residual["score_p"],
                "treated_control_residual_score_fdr": residual["score_fdr"],
                "treated_control_residual_enrichment_NES": residual_fg.get("NES", np.nan),
                "treated_control_residual_enrichment_oriented_NES": residual_oriented_nes,
                "treated_control_residual_enrichment_fdr": residual_fg.get("padj", np.nan),
                "restoration_index": ri,
                "restoration_index_ci_low": ri_lo,
                "restoration_index_ci_high": ri_hi,
                "restoration_index_bootstrap_resamples": N_BOOT,
                "ri_stability_gate": bool(gate),
                "treatment_classification": classification,
                "classification_rule_version": "HFpEF_phase3_method_implementation_lock_v1",
                "hEHT_result_accessed": False,
            }
        )

restoration = pd.DataFrame(restoration_rows)
restoration.to_csv(ROOT / "metadata/HFpEF_treatment_restoration_v1.tsv", sep="\t", index=False)
restoration.to_csv(OUT / "projection/complete_primary_supporting_restoration_v1.tsv.gz", sep="\t", index=False, compression="gzip")

# Drug-comparison state for the four formal primary modules.
comparison = {}
for mid in primary_ids:
    sub = restoration[(restoration.module_id == mid) & (restoration.treatment_tier == "PRIMARY")].set_index("drug")
    e, t = sub.loc["EMPAGLIFLOZIN"], sub.loc["TYA018"]
    if e.treatment_classification == "REVERSED" and t.treatment_classification == "REVERSED":
        state = "SHARED_RESTORATION"
    elif e.treatment_classification == "REVERSED" and t.treatment_classification in {"PERSISTENT", "MODEL_NOT_CONSERVED"}:
        state = "EMPA_SELECTIVE"
    elif t.treatment_classification == "REVERSED" and e.treatment_classification in {"PERSISTENT", "MODEL_NOT_CONSERVED"}:
        state = "TYA_SELECTIVE"
    elif (
        "DISCORDANT" in {e.treatment_classification, t.treatment_classification}
        or (
            np.sign(e.treatment_score_difference_oriented) != np.sign(t.treatment_score_difference_oriented)
            and abs(e.treatment_score_hedges_g) >= 0.50
            and abs(t.treatment_score_hedges_g) >= 0.50
            and (e.treatment_score_ci_high < 0 or e.treatment_score_ci_low > 0 or t.treatment_score_ci_high < 0 or t.treatment_score_ci_low > 0)
        )
    ):
        state = "DIRECTIONALLY_DIFFERENT"
    else:
        state = "PERSISTENT_BOTH"
    comparison[mid] = state

class_table = restoration.copy()
class_table["drug_comparison_state"] = class_table["module_id"].map(comparison)
class_table.to_csv(ROOT / "metadata/HFpEF_treatment_classification_v1.tsv", sep="\t", index=False)

# Display-only Phase 2 support terminology for formal primary modules.
display_support = consensus[["module_id", "cross_model_consensus", "n_supporting_models"]].copy()
display_support["consensus_display_term"] = np.select(
    [display_support.n_supporting_models.eq(3), display_support.n_supporting_models.eq(2)],
    ["ALL_THREE_MODEL_SUPPORTED", "CROSS_MODEL_SUPPORTED"],
    default="OTHER_FROZEN_PHASE2_STATE",
)
display_support.to_csv(OUT / "projection/phase3_consensus_display_terminology_v1.tsv", sep="\t", index=False)

# Phase 4 gate: primary modules only; hEHT remains unread.
het_rows = []
for mid in primary_ids:
    sub = restoration[(restoration.module_id == mid) & (restoration.treatment_tier == "PRIMARY")].set_index("drug")
    e, t = sub.loc["EMPAGLIFLOZIN"], sub.loc["TYA018"]
    empa_counter = e.treatment_score_difference_oriented < 0 and e.restoration_index > 0 and e.treatment_enrichment_oriented_NES < 0
    if e.treatment_classification == "REVERSED":
        status = "HET_PRIMARY"
        basis = "EMPAGLIFLOZIN_REVERSED"
    elif empa_counter or t.treatment_classification == "REVERSED":
        status = "HET_SUPPORTING"
        basis = "EMPA_DIRECTIONAL_COUNTEREVIDENCE" if empa_counter else "TYA018_REVERSED_DRUG_SPECIFIC_QUESTION"
    else:
        status = "NOT_ELIGIBLE_HET"
        basis = "NO_PRELOCKED_HET_ENTRY_EVIDENCE"
    het_rows.append(
        {
            "module_id": mid,
            "cell_type": e.cell_type,
            "original_anchor": e.original_anchor,
            "empagliflozin_classification": e.treatment_classification,
            "tya018_classification": t.treatment_classification,
            "drug_comparison_state": comparison[mid],
            "phase4_hET_eligibility": status,
            "eligibility_basis": basis,
            "eligibility_rule_version": "HFpEF_phase3_method_implementation_lock_v1",
            "GSE329125_result_accessed": False,
        }
    )
het = pd.DataFrame(het_rows)
het.to_csv(ROOT / "metadata/HFpEF_phase4_hET_eligibility_v1.tsv", sep="\t", index=False)

primary_rest = restoration[restoration.treatment_tier.eq("PRIMARY")]
n_reversed_modules = primary_rest.loc[primary_rest.treatment_classification.eq("REVERSED"), "module_id"].nunique()
n_evaluable = int((primary_rest.treatment_classification != "MODEL_NOT_CONSERVED").sum())
n_counter = int(
    (
        (primary_rest.treatment_score_difference_oriented < 0)
        & (primary_rest.treatment_enrichment_oriented_NES < 0)
        & (primary_rest.restoration_index > 0)
    ).sum()
)
if n_reversed_modules >= 2 and n_evaluable == 8 and len(comparison) == 4:
    verdict = "THERAPEUTIC_RESTORATION_STRONG_PASS"
elif n_reversed_modules >= 1 or n_counter >= 2:
    verdict = "THERAPEUTIC_RESTORATION_LIMITED_PASS"
else:
    verdict = "THERAPEUTIC_RESTORATION_FAIL"

summary = {
    "verdict": verdict,
    "primary_modules": 4,
    "supporting_modules": 19,
    "prohibited_modules": 59,
    "restoration_rows": int(len(restoration)),
    "primary_classification_counts": primary_rest.treatment_classification.value_counts().to_dict(),
    "supporting_classification_counts": restoration[restoration.treatment_tier.eq("SUPPORTING")].treatment_classification.value_counts().to_dict(),
    "drug_comparison_counts": pd.Series(comparison).value_counts().to_dict(),
    "reversed_primary_modules": int(n_reversed_modules),
    "evaluable_primary_module_drug_cells": n_evaluable,
    "primary_two_layer_counter_direction_cells_with_positive_RI": n_counter,
    "phase4_eligibility_counts": het.phase4_hET_eligibility.value_counts().to_dict(),
    "hEHT_accessed": False,
    "phase4_started": False,
}
(OUT / "phase3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps(summary, indent=2))
