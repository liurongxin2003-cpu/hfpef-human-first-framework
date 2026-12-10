#!/usr/bin/env python3
"""Compute frozen human-to-mouse translational fidelity components and states."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.proportion import proportion_confint


ROOT = Path(".")
RESULTS = ROOT / "results" / "phase2"
PROJECTION = RESULTS / "projection"
FIGSOURCE = RESULTS / "figure_source"
PROJECTION.mkdir(parents=True, exist_ok=True)
FIGSOURCE.mkdir(parents=True, exist_ok=True)
DATASETS = ["GSE245034", "GSE249409", "GSE236584"]


def split_genes(value: object) -> list[str]:
    if pd.isna(value) or not str(value):
        return []
    return [x for x in str(value).split(";") if x]


def seed_for(tag: str) -> int:
    return int(hashlib.sha256(tag.encode("utf-8")).hexdigest()[:8], 16)


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denom = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denom) if denom > 0 else np.nan


def bootstrap_gene_stat(x: np.ndarray, y: np.ndarray, fn, tag: str, n_boot: int = 1000) -> tuple[float, float]:
    rng = np.random.default_rng(seed_for(tag))
    values = []
    n = len(x)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        value = fn(x[idx], y[idx])
        if np.isfinite(value):
            values.append(value)
    return tuple(np.quantile(values, [0.025, 0.975])) if values else (np.nan, np.nan)


def hedges_g(control: np.ndarray, hfpef: np.ndarray) -> float:
    n0, n1 = len(control), len(hfpef)
    if n0 < 2 or n1 < 2:
        return np.nan
    pooled_var = ((n0 - 1) * np.var(control, ddof=1) + (n1 - 1) * np.var(hfpef, ddof=1)) / (n0 + n1 - 2)
    if pooled_var <= 0 or not np.isfinite(pooled_var):
        return np.nan
    d = (np.mean(hfpef) - np.mean(control)) / np.sqrt(pooled_var)
    correction = 1 - 3 / (4 * (n0 + n1) - 9)
    return float(correction * d)


def bootstrap_hedges(control: np.ndarray, hfpef: np.ndarray, tag: str, n_boot: int = 2000) -> tuple[float, float]:
    rng = np.random.default_rng(seed_for(tag))
    values = []
    for _ in range(n_boot):
        c = control[rng.integers(0, len(control), len(control))]
        h = hfpef[rng.integers(0, len(hfpef), len(hfpef))]
        value = hedges_g(c, h)
        if np.isfinite(value):
            values.append(value)
    return tuple(np.quantile(values, [0.025, 0.975])) if values else (np.nan, np.nan)


def clip01(value: float) -> float:
    return float(np.clip(value, 0, 1)) if np.isfinite(value) else np.nan


def sample_component(oriented_g: float) -> float:
    if not np.isfinite(oriented_g) or oriented_g <= 0:
        return 0.0
    return min(abs(oriented_g) / 0.8, 1.0)


def classify(row: dict) -> str:
    required = [row["mouse_NES"], row["spearman_rho"], row["effect_cosine_similarity"], row["sample_score_hedges_g"]]
    if row["coverage_status"] != "ORTHOLOG_PASS" or row["n_paired_modelled_core_genes"] < 10 or not all(np.isfinite(x) for x in required):
        return "NOT_EVALUABLE"
    if (
        row["direction_concordance"] == 1
        and row["core_gene_sign_concordance"] >= 0.60
        and row["spearman_rho"] >= 0.20
        and row["effect_cosine_similarity"] >= 0.20
        and row["mouse_enrichment_fdr"] <= 0.10
        and row["fidelity_score"] >= 0.70
    ):
        return "HIGH_FIDELITY"
    support_checks = sum([
        row["core_gene_sign_concordance"] >= 0.55,
        row["spearman_rho"] >= 0,
        row["effect_cosine_similarity"] >= 0,
        row["human_oriented_sample_hedges_g"] > 0,
        row["mouse_enrichment_fdr"] <= 0.25,
    ])
    if row["direction_concordance"] == 1 and row["fidelity_score"] >= 0.50 and support_checks >= 3:
        return "PARTIAL_FIDELITY"
    return "DISCORDANT"


def main() -> None:
    modules = pd.read_csv(ROOT / "metadata" / "HFpEF_projection_modules_v1.tsv", sep="\t")
    modules = modules[modules.module_status.isin(["PROJECTION_READY", "SINGLETON_VALID"])].copy()
    coverage = pd.read_csv(ROOT / "metadata" / "HFpEF_module_ortholog_coverage_v1.tsv", sep="\t")
    ortholog = pd.read_csv(ROOT / "metadata" / "HFpEF_human_mouse_ortholog_map_v1.tsv", sep="\t", low_memory=False)
    ortholog = ortholog[ortholog.one_to_one_status].copy()
    ortholog["mouse_gene_symbol"] = ortholog.mouse_gene_symbols
    ortholog = ortholog.set_index("human_gene_symbol")
    manifest = pd.read_csv(ROOT / "metadata" / "HFpEF_mouse_sample_manifest_v1.tsv", sep="\t")

    human_diff = {
        cell: pd.read_csv(ROOT / "results" / "phase1" / "differential" / f"{cell}_genome_wide_limma_voom.tsv.gz", sep="\t")
        for cell in modules.cell_type.unique()
    }
    for cell, frame in human_diff.items():
        human_diff[cell] = frame.set_index("gene_symbol")

    all_rows = []
    score_rows = []
    for dataset in DATASETS:
        mouse_diff = pd.read_csv(RESULTS / "differential" / f"{dataset}_genome_wide_limma_voom.tsv.gz", sep="\t")
        mouse_diff = mouse_diff.set_index("mouse_gene_symbol")
        expression = pd.read_csv(RESULTS / "mouse_expression" / f"{dataset}_voom_logCPM.tsv.gz", sep="\t")
        expression = expression.set_index("mouse_gene_symbol")
        sample_meta = manifest[(manifest.dataset == dataset) & manifest.phase2_included].copy()
        sample_meta = sample_meta.set_index("sample_id").reindex(expression.columns)
        enrichment = pd.concat([
            pd.read_csv(RESULTS / "enrichment" / f"{dataset}_PRIMARY_module_fgsea.tsv", sep="\t"),
            pd.read_csv(RESULTS / "enrichment" / f"{dataset}_SECONDARY_module_fgsea.tsv", sep="\t"),
        ], ignore_index=True).set_index("module_id")

        for module in modules.itertuples():
            tier = "PRIMARY" if module.module_status == "PROJECTION_READY" else "SECONDARY"
            cov = coverage[(coverage.module_id == module.module_id) & (coverage.dataset == dataset)].iloc[0]
            core_human = split_genes(module.core_genes)
            map_rows = ortholog.loc[sorted(set(core_human) & set(ortholog.index))].copy()
            human_table = human_diff[module.cell_type]
            pairs = []
            for human_gene, map_row in map_rows.iterrows():
                mouse_gene = map_row.mouse_gene_symbol
                if (
                    human_gene in human_table.index and mouse_gene in mouse_diff.index
                    and bool(human_table.loc[human_gene, "filter_pass"])
                    and bool(mouse_diff.loc[mouse_gene, "filter_pass"])
                ):
                    pairs.append((human_gene, mouse_gene,
                                  float(human_table.loc[human_gene, "log2FC"]),
                                  float(mouse_diff.loc[mouse_gene, "log2FC"])))
            n_pairs = len(pairs)
            human_effects = np.array([x[2] for x in pairs], dtype=float)
            mouse_effects = np.array([x[3] for x in pairs], dtype=float)
            direction_sign = 1 if module.direction == "UP" else -1

            if n_pairs:
                successes = int(np.sum(np.sign(mouse_effects) == direction_sign))
                sign_concordance = successes / n_pairs
                sign_low, sign_high = proportion_confint(successes, n_pairs, alpha=0.05, method="wilson")
            else:
                successes, sign_concordance, sign_low, sign_high = 0, np.nan, np.nan, np.nan

            if n_pairs >= 10:
                rho = float(spearmanr(human_effects, mouse_effects).statistic)
                rho_low, rho_high = bootstrap_gene_stat(
                    human_effects, mouse_effects,
                    lambda x, y: float(spearmanr(x, y).statistic),
                    f"{dataset}|{module.module_id}|rho",
                )
                cos = cosine(human_effects, mouse_effects)
                cos_low, cos_high = bootstrap_gene_stat(
                    human_effects, mouse_effects, cosine,
                    f"{dataset}|{module.module_id}|cosine",
                )
            else:
                rho = rho_low = rho_high = cos = cos_low = cos_high = np.nan

            mouse_genes = sorted(set(map_rows.mouse_gene_symbol) & set(expression.index))
            expr = expression.loc[mouse_genes].to_numpy(dtype=float) if mouse_genes else np.empty((0, expression.shape[1]))
            if len(mouse_genes):
                sd = expr.std(axis=1, ddof=1)
                expr = expr[sd > 0]
                sd = sd[sd > 0]
                z = (expr - expr.mean(axis=1, keepdims=True)) / sd[:, None]
                sample_scores = z.mean(axis=0)
                control = sample_scores[sample_meta.group.to_numpy() == "CONTROL"]
                hfpef = sample_scores[sample_meta.group.to_numpy() == "HFPEF"]
                g = hedges_g(control, hfpef)
                g_low, g_high = bootstrap_hedges(control, hfpef, f"{dataset}|{module.module_id}|hedges")
                for sample_id, group, value in zip(sample_meta.index, sample_meta.group, sample_scores):
                    score_rows.append({"dataset": dataset, "module_id": module.module_id, "tier": tier,
                                       "sample_id": sample_id, "group": group, "module_score": value})
            else:
                g = g_low = g_high = np.nan
            oriented_g = direction_sign * g if np.isfinite(g) else np.nan
            oriented_g_low = min(direction_sign * g_low, direction_sign * g_high) if np.isfinite(g_low) else np.nan
            oriented_g_high = max(direction_sign * g_low, direction_sign * g_high) if np.isfinite(g_high) else np.nan

            enr = enrichment.loc[module.module_id]
            mouse_nes = float(enr.NES) if pd.notna(enr.NES) else np.nan
            mouse_fdr = float(enr.padj) if pd.notna(enr.padj) else np.nan
            direction_concordance = int(np.sign(mouse_nes) == direction_sign) if np.isfinite(mouse_nes) and mouse_nes != 0 else 0
            components = {
                "component_direction": float(direction_concordance),
                "component_sign": sign_concordance,
                "component_rank": clip01((rho + 1) / 2),
                "component_cosine": clip01((cos + 1) / 2),
                "component_enrichment": min(abs(mouse_nes) / 2, 1.0) if np.isfinite(mouse_nes) else np.nan,
                "component_sample_score": sample_component(oriented_g),
            }
            fidelity_score = float(np.mean(list(components.values()))) if all(np.isfinite(x) for x in components.values()) else np.nan
            lower_components = [
                components["component_direction"], sign_low, clip01((rho_low + 1) / 2),
                clip01((cos_low + 1) / 2), components["component_enrichment"], sample_component(oriented_g_low),
            ]
            upper_components = [
                components["component_direction"], sign_high, clip01((rho_high + 1) / 2),
                clip01((cos_high + 1) / 2), components["component_enrichment"], sample_component(oriented_g_high),
            ]
            score_low = float(np.mean(lower_components)) if all(np.isfinite(x) for x in lower_components) else np.nan
            score_high = float(np.mean(upper_components)) if all(np.isfinite(x) for x in upper_components) else np.nan

            row = {
                "module_id": module.module_id, "module_projection_tier": tier,
                "module_status": module.module_status, "cell_type": module.cell_type,
                "human_direction": module.direction, "human_readable_label": module.human_readable_label,
                "dataset": dataset, "mouse_model": {
                    "GSE245034": "HFD_LNAME_TENAYA", "GSE249409": "HFD_MTAC_TENAYA",
                    "GSE236584": "HFD_LNAME_INDEPENDENT",
                }[dataset],
                "coverage_status": cov.coverage_status,
                "human_core_gene_count": int(cov.human_core_gene_count),
                "one_to_one_mapped_core_gene_count": int(cov.one_to_one_mapped_core_gene_count),
                "ortholog_core_coverage": float(cov.ortholog_core_coverage),
                "platform_measured_core_gene_count": int(cov.platform_measured_core_gene_count),
                "platform_core_coverage_of_human": float(cov.platform_core_coverage_of_human),
                "n_paired_modelled_core_genes": n_pairs,
                "paired_gene_effects": ";;".join(f"{h}|{m}|human={he:.6g}|mouse={me:.6g}" for h, m, he, me in pairs),
                "mouse_enrichment_ES": float(enr.ES) if pd.notna(enr.ES) else np.nan,
                "mouse_NES": mouse_nes,
                "mouse_enrichment_p": float(enr.pval) if pd.notna(enr.pval) else np.nan,
                "mouse_enrichment_fdr": mouse_fdr,
                "mouse_enrichment_log2err": float(enr.log2err) if pd.notna(enr.log2err) else np.nan,
                "mouse_leading_edge_genes": enr.leading_edge_mouse_genes if pd.notna(enr.leading_edge_mouse_genes) else "",
                "direction_concordance": direction_concordance,
                "core_gene_direction_matches": successes,
                "core_gene_sign_concordance": sign_concordance,
                "core_gene_sign_concordance_ci_low": sign_low,
                "core_gene_sign_concordance_ci_high": sign_high,
                "spearman_rho": rho, "spearman_rho_ci_low": rho_low, "spearman_rho_ci_high": rho_high,
                "effect_cosine_similarity": cos, "effect_cosine_ci_low": cos_low, "effect_cosine_ci_high": cos_high,
                "sample_score_hedges_g": g, "sample_score_hedges_g_ci_low": g_low, "sample_score_hedges_g_ci_high": g_high,
                "human_oriented_sample_hedges_g": oriented_g,
                "human_oriented_sample_hedges_g_ci_low": oriented_g_low,
                "human_oriented_sample_hedges_g_ci_high": oriented_g_high,
                **components, "fidelity_score": fidelity_score,
                "fidelity_score_ci_low": score_low, "fidelity_score_ci_high": score_high,
                "multiple_testing_stratum": f"{dataset}_{tier}",
                "treatment_data_accessed": False,
            }
            row["fidelity_classification"] = classify(row)
            all_rows.append(row)

    fidelity = pd.DataFrame(all_rows)
    fidelity.to_csv(ROOT / "metadata" / "HFpEF_translational_fidelity_v1.tsv", sep="\t", index=False)
    pd.DataFrame(score_rows).to_csv(PROJECTION / "mouse_sample_module_scores_v1.tsv.gz", sep="\t", index=False, compression="gzip")

    support_states = {"HIGH_FIDELITY", "PARTIAL_FIDELITY"}
    consensus_rows = []
    primary = fidelity[fidelity.module_projection_tier == "PRIMARY"]
    for module_id, group in primary.groupby("module_id"):
        by_ds = group.set_index("dataset")
        evaluable = group[group.fidelity_classification != "NOT_EVALUABLE"]
        support = set(group[group.fidelity_classification.isin(support_states)].dataset)
        directions = set(np.where(evaluable.mouse_NES > 0, "UP", "DOWN"))
        if len(evaluable) < 2:
            state = "NOT_EVALUABLE"
        elif len(directions) > 1 or len(support) == 0:
            state = "CROSS_MODEL_DISCORDANT"
        elif {"GSE245034", "GSE236584"}.issubset(support) and "GSE249409" not in support:
            state = "MODEL_CLASS_CONSERVED"
        elif len(support) >= 2 and "GSE249409" in support and bool(support & {"GSE245034", "GSE236584"}):
            state = "PAN_MODEL_CONSERVED"
        elif len(support) == 1:
            state = "MODEL_SPECIFIC"
        else:
            state = "CROSS_MODEL_DISCORDANT"
        first = group.iloc[0]
        consensus_rows.append({
            "module_id": module_id, "cell_type": first.cell_type,
            "human_direction": first.human_direction, "human_readable_label": first.human_readable_label,
            "cross_model_consensus": state, "n_evaluable_models": len(evaluable),
            "n_supporting_models": len(support), "supporting_datasets": ";".join(sorted(support)),
            "mouse_enrichment_directions": ";".join(f"{r.dataset}:{'UP' if r.mouse_NES > 0 else 'DOWN'}" for r in evaluable.itertuples()),
            "per_model_classifications": ";".join(f"{r.dataset}:{r.fidelity_classification}" for r in group.itertuples()),
            "mean_fidelity_score_evaluable": evaluable.fidelity_score.mean() if len(evaluable) else np.nan,
            "minimum_fidelity_score_evaluable": evaluable.fidelity_score.min() if len(evaluable) else np.nan,
        })
    consensus = pd.DataFrame(consensus_rows)
    consensus.to_csv(ROOT / "metadata" / "HFpEF_cross_model_consensus_v1.tsv", sep="\t", index=False)

    eligibility_rows = []
    consensus_map = consensus.set_index("module_id").cross_model_consensus.to_dict()
    for module in modules.itertuples():
        tier = "PRIMARY" if module.module_status == "PROJECTION_READY" else "SECONDARY"
        gse = fidelity[(fidelity.module_id == module.module_id) & (fidelity.dataset == "GSE245034")].iloc[0]
        state = consensus_map.get(module.module_id, "SECONDARY_NOT_FORMALLY_CLASSIFIED")
        disease_support = gse.coverage_status == "ORTHOLOG_PASS" and gse.fidelity_classification in support_states
        if tier == "PRIMARY" and disease_support and state in {"PAN_MODEL_CONSERVED", "MODEL_CLASS_CONSERVED"}:
            eligibility = "TREATMENT_PRIMARY"
        elif (tier == "PRIMARY" and disease_support and state == "MODEL_SPECIFIC") or (tier == "SECONDARY" and disease_support):
            eligibility = "TREATMENT_SUPPORTING"
        else:
            eligibility = "NOT_ELIGIBLE_FOR_TREATMENT"
        eligibility_rows.append({
            "module_id": module.module_id, "module_projection_tier": tier,
            "cell_type": module.cell_type, "human_direction": module.direction,
            "human_readable_label": module.human_readable_label,
            "GSE245034_coverage_status": gse.coverage_status,
            "GSE245034_fidelity_classification": gse.fidelity_classification,
            "cross_model_consensus": state, "treatment_eligibility": eligibility,
            "eligibility_rule_version": "HFpEF_phase2_method_implementation_lock_v1",
            "treatment_result_used_for_eligibility": False,
        })
    eligibility = pd.DataFrame(eligibility_rows)
    eligibility.to_csv(ROOT / "metadata" / "HFpEF_phase3_treatment_eligibility_v1.tsv", sep="\t", index=False)

    conserved = consensus.cross_model_consensus.isin(["PAN_MODEL_CONSERVED", "MODEL_CLASS_CONSERVED"])
    conserved_ct = consensus.loc[conserved, "cell_type"].nunique()
    primary_support = primary[primary.fidelity_classification.isin(support_states)]
    strong = conserved.sum() >= 3 and conserved_ct >= 2 and len(primary_support) >= 6 and primary_support.dataset.nunique() >= 2
    any_treatment = eligibility[eligibility.module_projection_tier == "PRIMARY"].treatment_eligibility.isin(
        ["TREATMENT_PRIMARY", "TREATMENT_SUPPORTING"]
    ).any()
    if strong:
        verdict = "TRANSLATIONAL_FIDELITY_STRONG_PASS"
    elif any_treatment and conserved.any():
        verdict = "TRANSLATIONAL_FIDELITY_LIMITED_PASS"
    else:
        verdict = "TRANSLATIONAL_FIDELITY_FAIL"

    fidelity.to_csv(PROJECTION / "complete_primary_secondary_fidelity_components_v1.tsv.gz", sep="\t", index=False, compression="gzip")
    summary = {
        "verdict": verdict,
        "primary_modules": int((modules.module_status == "PROJECTION_READY").sum()),
        "secondary_modules": int((modules.module_status == "SINGLETON_VALID").sum()),
        "fidelity_rows": len(fidelity),
        "primary_classification_counts": primary.fidelity_classification.value_counts().to_dict(),
        "secondary_classification_counts": fidelity[fidelity.module_projection_tier == "SECONDARY"].fidelity_classification.value_counts().to_dict(),
        "consensus_counts": consensus.cross_model_consensus.value_counts().to_dict(),
        "treatment_eligibility_counts": eligibility.treatment_eligibility.value_counts().to_dict(),
        "conserved_primary_modules": int(conserved.sum()),
        "conserved_primary_cell_types": int(conserved_ct),
        "primary_supporting_module_model_rows": len(primary_support),
        "primary_supporting_datasets": int(primary_support.dataset.nunique()),
        "treatment_analysis_run": False,
        "phase3_started": False,
    }
    with open(RESULTS / "phase2_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
