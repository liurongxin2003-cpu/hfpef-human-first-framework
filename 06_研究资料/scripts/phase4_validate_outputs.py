#!/usr/bin/env python3
"""Mechanical Phase 4 deliverable validation; no result recomputation."""

from __future__ import annotations

import ast
import json
from pathlib import Path

import pandas as pd


ROOT=Path(__file__).resolve().parents[1]
checks={}
def require(name,value):
    checks[name]=bool(value)
    if not value: raise AssertionError(name)

formal={"HFPM_CM_DOWN_014","HFPM_EC1_DOWN_008"}
excluded={"HFPM_FB_DOWN_001","HFPM_FB_DOWN_003"}
manifest=pd.read_csv(ROOT/"metadata/HFpEF_hET_sample_manifest_v1.tsv",sep="\t")
require("manifest_12_samples",len(manifest)==12 and manifest.sample_id.nunique()==12)
require("four_groups_n3",manifest.group.value_counts().to_dict()=={"CTRL":3,"FIBRO":3,"HFPEF":3,"HFPEF_SGLT2I":3})
require("biological_replicates_1_2_3",manifest.groupby("group").biological_replicate.apply(lambda x:set(x)=={1,2,3}).all())
require("processed_no_renormalization",set(manifest.normalization_action)=={"USE_AS_PROCESSED_NO_RENORMALIZATION"})

probe=pd.read_csv(ROOT/"metadata/HFpEF_hET_probe_gene_map_v1.tsv",sep="\t")
require("probe_map_58341",len(probe)==58341)
require("selected_unique_genes_34729",int(probe.selected_for_gene.sum())==34729 and probe.loc[probe.selected_for_gene,"mapped_gene_symbol"].nunique()==34729)
require("probe_selection_rule_frozen",set(probe.loc[probe.eligible_for_gene_collapse,"collapse_rule"])=={"HIGHEST_12_SAMPLE_MEAN_THEN_VARIANCE_THEN_PROBE_ID"})

coverage=pd.read_csv(ROOT/"metadata/HFpEF_hET_module_coverage_v1.tsv",sep="\t")
require("coverage_exact_two",len(coverage)==2 and set(coverage.module_id)==formal)
require("both_coverage_pass",set(coverage.coverage_status)=={"HET_COVERAGE_PASS"})
require("coverage_counts_22_55",set(coverage.measured_core_genes)=={22,55})

for contrast in ["HFPEF_VS_CTRL","SGLT2I_VS_HFPEF","SGLT2I_VS_CTRL","FIBRO_VS_CTRL"]:
    d=pd.read_csv(ROOT/f"results/phase4/differential/{contrast}_complete_limma.tsv.gz",sep="\t")
    require(f"full_gene_table_{contrast}",len(d)==34729 and d.human_gene_symbol.nunique()==34729)

validation=pd.read_csv(ROOT/"metadata/HFpEF_hET_validation_v1.tsv",sep="\t")
require("validation_exact_formal_modules",len(validation)==2 and set(validation.module_id)==formal)
require("excluded_modules_not_tested",set(validation.module_id).isdisjoint(excluded))
require("both_model_not_conserved",set(validation.hET_pharmacology_class)=={"HET_MODEL_NOT_CONSERVED"})
require("GSE249412_unread_validation",not validation.GSE249412_accessed.astype(str).str.lower().eq("true").any())

cross=pd.read_csv(ROOT/"metadata/HFpEF_cross_system_pharmacology_v1.tsv",sep="\t")
require("cross_exact_formal_modules",len(cross)==2 and set(cross.module_id)==formal)
require("cross_classes_partial_discordant",set(cross.cross_system_classification)=={"PARTIAL_CONCORDANCE","CROSS_SYSTEM_DISCORDANT"})
require("no_TYA_hET_mapping",not any("TYA" in str(c).upper() for c in cross.columns))

core=pd.read_csv(ROOT/"results/phase4/projection/GSE329125_complete_core_gene_effects_v1.tsv",sep="\t")
require("complete_77_core_genes",len(core)==77 and core[["module_id","human_gene_symbol"]].drop_duplicates().shape[0]==77)

phase5=pd.read_csv(ROOT/"metadata/HFpEF_phase5_snRNA_eligibility_v1.tsv",sep="\t")
require("phase5_four_modules",len(phase5)==4 and set(phase5.module_id)==formal|excluded)
require("phase5_gate_counts",phase5.phase5_snRNA_eligibility.value_counts().to_dict()=={"NOT_ELIGIBLE_SNRNA":3,"SNRNA_SUPPORTING":1})
require("GSE249412_unread_gate",not phase5.GSE249412_result_accessed.astype(str).str.lower().eq("true").any())

summary=json.loads((ROOT/"results/phase4/phase4_summary.json").read_text(encoding="utf-8"))
require("fail_verdict",summary["verdict"]=="HET_VALIDATION_FAIL")
require("phase5_not_started",summary["phase5_started"] is False)
require("GSE249412_not_accessed",summary["GSE249412_accessed"] is False)

for script in ROOT.glob("scripts/phase4_*.py"):
    ast.parse(script.read_text(encoding="utf-8"),filename=str(script))
checks["python_scripts_parse"]=True

stem=ROOT/"figures/phase4_drafts/HFpEF_Figure5_phase4_draft"
for suffix in [".svg",".pdf",".png",".tiff"]:
    p=stem.with_suffix(suffix); require(f"figure_export_{suffix[1:]}",p.exists() and p.stat().st_size>10000)
require("svg_editable_text","<text" in stem.with_suffix(".svg").read_text(encoding="utf-8"))
main_sources=list((ROOT/"results/phase4/figure_source").glob("Figure5[A-E]_*.tsv"))
require("five_main_figure_sources",len(main_sources)==5)

lock=ROOT/"docs/HFpEF_phase4_method_implementation_lock_v1.md"; result=ROOT/"results/phase4/phase4_hET_model_summary.json"
require("method_lock_predates_formal_result",lock.stat().st_mtime<result.stat().st_mtime)

out=ROOT/"results/phase4/phase4_output_validation_v1.json"
out.write_text(json.dumps({"validation":"PASS","checks":checks},indent=2),encoding="utf-8")
print(json.dumps({"validation":"PASS","n_checks":len(checks)},indent=2))
