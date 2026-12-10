#!/usr/bin/env python3
"""Mechanical validation of Phase 3 frozen deliverables; no effect recomputation."""

from __future__ import annotations

import ast
import gzip
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
checks: dict[str, bool] = {}


def require(name: str, value: bool) -> None:
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)


primary_ids = {"HFPM_CM_DOWN_014", "HFPM_EC1_DOWN_008", "HFPM_FB_DOWN_001", "HFPM_FB_DOWN_003"}
manifest = pd.read_csv(ROOT / "metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv", sep="\t")
require("manifest_38_independent_animals", len(manifest) == 38 and manifest.animal_id.nunique() == 38)
require("group_counts_8_8_11_11", manifest.phase3_group.value_counts().to_dict() == {
    "HFPEF_EMPAGLIFLOZIN": 11, "HFPEF_TYA018": 11, "CONTROL": 8, "HFPEF_VEHICLE": 8
})
require("all_female", manifest.sex.str.lower().eq("female").all())

elig = pd.read_csv(ROOT / "metadata/HFpEF_phase3_treatment_eligibility_v1.tsv", sep="\t")
require("eligibility_frozen_4_19_59", elig.treatment_eligibility.value_counts().to_dict() == {
    "NOT_ELIGIBLE_FOR_TREATMENT": 59, "TREATMENT_SUPPORTING": 19, "TREATMENT_PRIMARY": 4
})
require("exact_primary_set", set(elig.loc[elig.treatment_eligibility.eq("TREATMENT_PRIMARY"), "module_id"]) == primary_ids)

with gzip.open(ROOT / "results/phase3/preflight/GSE245034_four_group_counts.tsv.gz", "rt") as handle:
    require("formal_count_columns_38", len(handle.readline().rstrip("\n").split("\t")) == 39)

contrasts = ["DISEASE_VEHICLE_VS_CONTROL", "EMPA_VS_VEHICLE", "TYA018_VS_VEHICLE", "EMPA_VS_CONTROL", "TYA018_VS_CONTROL"]
for contrast in contrasts:
    d = pd.read_csv(ROOT / f"results/phase3/differential/{contrast}_genome_wide_limma_voom.tsv.gz", sep="\t")
    require(f"full_gene_table_{contrast}", len(d) == 29564)

rest = pd.read_csv(ROOT / "metadata/HFpEF_treatment_restoration_v1.tsv", sep="\t")
require("restoration_rows_46", len(rest) == 46)
require("primary_rows_8", len(rest.loc[rest.treatment_tier.eq("PRIMARY")]) == 8)
require("supporting_rows_38", len(rest.loc[rest.treatment_tier.eq("SUPPORTING")]) == 38)
require("no_prohibited_modules", set(rest.module_id).isdisjoint(set(elig.loc[elig.treatment_eligibility.eq("NOT_ELIGIBLE_FOR_TREATMENT"), "module_id"])))
require("classification_domain", set(rest.treatment_classification).issubset({"REVERSED", "PERSISTENT", "DISCORDANT", "MODEL_NOT_CONSERVED"}))
require("primary_class_counts", rest.loc[rest.treatment_tier.eq("PRIMARY"), "treatment_classification"].value_counts().to_dict() == {"PERSISTENT": 4, "MODEL_NOT_CONSERVED": 4})
require("hEHT_unread_in_restoration", not rest.hEHT_result_accessed.astype(str).str.lower().eq("true").any())

classification = pd.read_csv(ROOT / "metadata/HFpEF_treatment_classification_v1.tsv", sep="\t")
primary_class = classification.loc[classification.treatment_tier.eq("PRIMARY")]
require("primary_comparison_persistent_both", set(primary_class.drug_comparison_state) == {"PERSISTENT_BOTH"})

het = pd.read_csv(ROOT / "metadata/HFpEF_phase4_hET_eligibility_v1.tsv", sep="\t")
require("phase4_rows_exact_primary", len(het) == 4 and set(het.module_id) == primary_ids)
require("phase4_gate_counts", het.phase4_hET_eligibility.value_counts().to_dict() == {"HET_SUPPORTING": 2, "NOT_ELIGIBLE_HET": 2})
require("hEHT_unread_in_gate", not het.GSE329125_result_accessed.astype(str).str.lower().eq("true").any())

trajectory = pd.read_csv(ROOT / "results/phase3/projection/phase3_primary_core_gene_trajectories_v1.tsv.gz", sep="\t")
require("trajectory_101_genes_x4_groups", len(trajectory) == 404 and trajectory[["module_id", "mouse_gene_symbol"]].drop_duplicates().shape[0] == 101)

summary = json.loads((ROOT / "results/phase3/phase3_summary.json").read_text(encoding="utf-8"))
require("limited_pass_verdict", summary["verdict"] == "THERAPEUTIC_RESTORATION_LIMITED_PASS")
require("phase4_not_started", summary["phase4_started"] is False)
require("hEHT_not_accessed", summary["hEHT_accessed"] is False)

for script in ROOT.glob("scripts/phase3_*.py"):
    ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
checks["python_scripts_parse"] = True

stem = ROOT / "figures/phase3_drafts/HFpEF_Figure4_phase3_draft"
for suffix in (".svg", ".pdf", ".png", ".tiff"):
    path = stem.with_suffix(suffix)
    require(f"figure_export_{suffix[1:]}", path.exists() and path.stat().st_size > 10_000)
require("svg_editable_text", "<text" in stem.with_suffix(".svg").read_text(encoding="utf-8"))
require("five_figure_source_tables", len(list((ROOT / "results/phase3/figure_source").glob("Figure4*.tsv"))) == 5)

lock = ROOT / "docs/HFpEF_phase3_method_implementation_lock_v1.md"
model = ROOT / "results/phase3/phase3_treatment_model_summary.json"
require("method_lock_predates_formal_result_file", lock.stat().st_mtime < model.stat().st_mtime)

output = ROOT / "results/phase3/phase3_output_validation_v1.json"
output.write_text(json.dumps({"validation": "PASS", "checks": checks}, indent=2), encoding="utf-8")
print(json.dumps({"validation": "PASS", "n_checks": len(checks)}, indent=2))
