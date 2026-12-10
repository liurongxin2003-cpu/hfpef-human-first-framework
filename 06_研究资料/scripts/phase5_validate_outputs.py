from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

required = [
    "docs/HFpEF_phase5_snRNA_localization_v1.md",
    "docs/HFpEF_phase5_method_implementation_lock_v1.md",
    "metadata/HFpEF_snRNA_sample_manifest_v1.tsv",
    "metadata/HFpEF_snRNA_cell_annotation_v1.tsv",
    "metadata/HFpEF_snRNA_module_localization_v1.tsv",
    "metadata/HFpEF_bulk_snRNA_concordance_v1.tsv",
    "docs/thread_updates/HFpEF_phase5_update.md",
    "figures/phase5_drafts/HFpEF_Figure6_cellular_localization_v1.svg",
    "figures/phase5_drafts/HFpEF_Figure6_cellular_localization_v1.pdf",
    "figures/phase5_drafts/HFpEF_Figure6_cellular_localization_v1.png",
    "figures/phase5_drafts/HFpEF_Figure6_cellular_localization_v1.tiff",
]

checks = []
def check(name, value):
    checks.append((name, bool(value)))

for rel in required:
    check(f"exists:{rel}", (ROOT / rel).exists() and (ROOT / rel).stat().st_size > 0)

sm = pd.read_csv(ROOT / "metadata/HFpEF_snRNA_sample_manifest_v1.tsv", sep="\t")
check("eight_unique_animals", sm.animal_id.nunique() == 8 and len(sm) == 8)
check("two_animals_per_group", (sm.groupby("group").animal_id.nunique() == 2).all())
check("matched_orthogonal_only", sm.relationship_to_GSE245034.eq("MATCHED_ORTHOGONAL").all())
check("no_independent_validation", (~sm.independent_validation).all())
check("filtered_h5_only", sm.input_type.eq("filtered_feature_bc_matrix.h5").all())
check("prohibited_inputs_not_accessed", (~sm.molecule_info_accessed).all() and (~sm.FASTQ_SRA_accessed).all())

loc = pd.read_csv(ROOT / "metadata/HFpEF_snRNA_module_localization_v1.tsv", sep="\t")
check("only_frozen_module", set(loc.module_id) == {"HFPM_CM_DOWN_014"})
check("allowed_localization_states", set(loc.localization_class) <= {"CELLULAR_CONCORDANT","PARTIAL_LOCALIZATION","CELLULAR_DISCORDANT","NOT_EVALUABLE"})
check("animal_is_replicate", loc.biological_replicate.eq("animal").all())
check("n2_label_in_table", loc.n_animals_per_group.eq(2).all())

conc = pd.read_csv(ROOT / "metadata/HFpEF_bulk_snRNA_concordance_v1.tsv", sep="\t")
check("concordance_only_frozen_module", set(conc.module_id) == {"HFPM_CM_DOWN_014"})
check("correlation_not_causal", (~conc.causal_interpretation_permitted).all())

summary = json.loads((ROOT / "results/phase5/phase5_run_summary_v1.json").read_text(encoding="utf-8"))
check("allowed_final_verdict", summary["verdict"] in {"SNRNA_LOCALIZATION_SUPPORTIVE","SNRNA_LOCALIZATION_MIXED","SNRNA_LOCALIZATION_UNINFORMATIVE"})
check("no_other_modules", summary["other_modules_accessed"] is False)

doc = (ROOT / "docs/HFpEF_phase5_snRNA_localization_v1.md").read_text(encoding="utf-8")
for token in ["SNRNA_LOCALIZATION_MIXED", "MATCHED_ORTHOGONAL", "n = 2 animals/group", "PROJECT = INTEGRATION_REVIEW"]:
    check(f"doc_token:{token}", token in doc)
check("no_strong_validation_claim", "PHASE5 = STRONG_VALIDATION" not in doc)

qa = pd.DataFrame(checks, columns=["check", "pass"])
qa.to_csv(ROOT / "results/phase5/phase5_output_validation_v1.tsv", sep="\t", index=False)
print(qa.to_string(index=False))
if not qa["pass"].all():
    raise SystemExit(1)
