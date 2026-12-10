#!/usr/bin/env python3
"""Mechanical validation of frozen Phase 2 deliverables; does not recompute effects."""

from __future__ import annotations

import ast
import gzip
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
checks: dict[str, bool | int | str] = {}


def require(name: str, condition: bool) -> None:
    checks[name] = bool(condition)
    if not condition:
        raise AssertionError(name)


manifest = pd.read_csv(ROOT / "metadata/HFpEF_mouse_sample_manifest_v1.tsv", sep="\t")
require("sample_manifest_rows_60", len(manifest) == 60)
formal = manifest.loc[manifest["phase2_included"].astype(str).str.lower().eq("true")]
require("formal_samples_38", len(formal) == 38)
require("formal_group_counts", formal["group"].value_counts().to_dict() == {"HFPEF": 19, "CONTROL": 19})
g245 = formal.loc[formal["dataset"].eq("GSE245034")]
require("gse245034_vehicle_only_16", len(g245) == 16 and set(g245["treatment_metadata"]) == {"Vehicle"})

coverage = pd.read_csv(ROOT / "metadata/HFpEF_module_ortholog_coverage_v1.tsv", sep="\t")
require("ortholog_coverage_rows_444", len(coverage) == 444)

fidelity = pd.read_csv(ROOT / "metadata/HFpEF_translational_fidelity_v1.tsv", sep="\t")
require("fidelity_rows_246", len(fidelity) == 246)
require("fidelity_modules_82", fidelity["module_id"].nunique() == 82)
require("fidelity_models_3_each", fidelity.groupby("module_id")["dataset"].nunique().eq(3).all())
require("projection_tiers_26_56", fidelity.groupby("module_projection_tier")["module_id"].nunique().to_dict() == {"PRIMARY": 26, "SECONDARY": 56})
require("no_ambiguous_projection", not fidelity["module_status"].eq("ARCHITECTURALLY_AMBIGUOUS").any())
require("no_treatment_access", not fidelity["treatment_data_accessed"].astype(str).str.lower().eq("true").any())

consensus = pd.read_csv(ROOT / "metadata/HFpEF_cross_model_consensus_v1.tsv", sep="\t")
require("primary_consensus_26", len(consensus) == 26 and consensus["module_id"].nunique() == 26)

eligibility = pd.read_csv(ROOT / "metadata/HFpEF_phase3_treatment_eligibility_v1.tsv", sep="\t")
require("eligibility_rows_82", len(eligibility) == 82)
require(
    "eligibility_status_domain",
    set(eligibility["treatment_eligibility"]).issubset(
        {"TREATMENT_PRIMARY", "TREATMENT_SUPPORTING", "NOT_ELIGIBLE_FOR_TREATMENT"}
    ),
)
require("eligibility_blinded", not eligibility["treatment_result_used_for_eligibility"].astype(str).str.lower().eq("true").any())

expected_gene_rows = {"GSE245034": 29564, "GSE249409": 29564, "GSE236584": 54353}
for dataset, n_rows in expected_gene_rows.items():
    table = pd.read_csv(ROOT / f"results/phase2/differential/{dataset}_genome_wide_limma_voom.tsv.gz", sep="\t")
    require(f"{dataset}_full_gene_table", len(table) == n_rows)

for dataset, n_samples in {"GSE245034": 16, "GSE249409": 10, "GSE236584": 12}.items():
    with gzip.open(ROOT / f"results/phase2/preflight/counts_formal_contrasts/{dataset}_formal_counts.tsv.gz", "rt") as handle:
        n_columns = len(handle.readline().rstrip("\n").split("\t"))
    require(f"{dataset}_formal_count_columns", n_columns == n_samples + 1)

summary = json.loads((ROOT / "results/phase2/phase2_summary.json").read_text(encoding="utf-8"))
require("strong_pass_verdict", summary["verdict"] == "TRANSLATIONAL_FIDELITY_STRONG_PASS")
require("phase3_not_started", summary["phase3_started"] is False)
require("treatment_not_run", summary["treatment_analysis_run"] is False)

for script in ROOT.glob("scripts/phase2_*.py"):
    ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
checks["python_scripts_parse"] = True

figure_stem = ROOT / "figures/phase2_drafts/HFpEF_Figure3_phase2_draft"
for suffix in (".svg", ".pdf", ".png", ".tiff"):
    path = figure_stem.with_suffix(suffix)
    require(f"figure_export_{suffix[1:]}", path.exists() and path.stat().st_size > 10_000)
require("svg_retains_text", "<text" in figure_stem.with_suffix(".svg").read_text(encoding="utf-8"))

output = ROOT / "results/phase2/phase2_output_validation_v1.json"
output.write_text(json.dumps({"validation": "PASS", "checks": checks}, indent=2), encoding="utf-8")
print(json.dumps({"validation": "PASS", "n_checks": len(checks)}, indent=2))
