#!/usr/bin/env python3
"""Header/sample/count-structure audit for GSE245034 Phase 3; no contrasts."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/processed/phase2_mouse/GSE245034_TENAYA0046.counts.txt.gz"
OUT = ROOT / "results/phase3/preflight"
OUT.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(ROOT / "metadata/HFpEF_mouse_sample_manifest_v1.tsv", sep="\t")
manifest = manifest.loc[manifest["dataset"].eq("GSE245034")].copy()
manifest["phase3_group"] = manifest["group"].map(
    {
        "CONTROL": "CONTROL",
        "HFPEF": "HFPEF_VEHICLE",
        "HFPEF_EMPAGLIFLOZIN": "HFPEF_EMPAGLIFLOZIN",
        "HFPEF_TYA018": "HFPEF_TYA018",
    }
)
manifest["phase3_included"] = True
manifest["phase3_role"] = np.where(
    manifest["phase3_group"].isin(["CONTROL", "HFPEF_VEHICLE"]),
    "DISEASE_AND_TREATMENT_REFERENCE",
    "FORMAL_TREATMENT_GROUP",
)

counts = pd.read_csv(SOURCE, sep="\t", compression="gzip")
if counts.columns[0] != "Gene":
    raise RuntimeError("Unexpected gene column")
sample_columns = counts.columns[1:].tolist()
expected = manifest["matrix_column"].tolist()
if len(sample_columns) != 38 or set(sample_columns) != set(expected):
    raise RuntimeError("Count header and frozen manifest do not match exactly")
if counts["Gene"].duplicated().any():
    counts = counts.groupby("Gene", sort=False, as_index=False).sum(numeric_only=True)

ordered_manifest = manifest.set_index("matrix_column").loc[sample_columns].reset_index()
values = counts[sample_columns].to_numpy(dtype=float)
if not np.isfinite(values).all() or (values < 0).any():
    raise RuntimeError("Counts must be finite and non-negative")

qc_rows = []
for col in sample_columns:
    x = counts[col].to_numpy(dtype=float)
    qc_rows.append(
        {
            "sample_id": ordered_manifest.loc[ordered_manifest["matrix_column"].eq(col), "sample_id"].iloc[0],
            "animal_id": col,
            "phase3_group": ordered_manifest.loc[ordered_manifest["matrix_column"].eq(col), "phase3_group"].iloc[0],
            "library_size": float(x.sum()),
            "detected_genes": int((x > 0).sum()),
            "finite": bool(np.isfinite(x).all()),
            "nonnegative": bool((x >= 0).all()),
            "integer_exact_fraction": float(np.isclose(x, np.round(x), atol=0).mean()),
            "count_structure": "FRACTIONAL_ESTIMATED_COUNTS",
        }
    )

ordered_manifest.to_csv(ROOT / "metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv", sep="\t", index=False)
pd.DataFrame(qc_rows).to_csv(OUT / "GSE245034_phase3_count_qc_v1.tsv", sep="\t", index=False)
counts.rename(columns={"Gene": "mouse_gene_symbol"}).to_csv(
    OUT / "GSE245034_four_group_counts.tsv.gz", sep="\t", index=False, compression="gzip"
)

digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
audit = {
    "source_file": SOURCE.name,
    "source_sha256": digest,
    "header_samples": len(sample_columns),
    "unique_gene_symbols_after_aggregation": int(len(counts)),
    "group_counts": ordered_manifest["phase3_group"].value_counts().sort_index().to_dict(),
    "all_female": bool(ordered_manifest["sex"].str.lower().eq("female").all()),
    "independent_animal_ids": int(ordered_manifest["animal_id"].nunique()),
    "header_manifest_exact_set_match": True,
    "treatment_effect_fitted": False,
    "hEHT_accessed": False,
}
(OUT / "GSE245034_phase3_header_audit_v1.json").write_text(
    json.dumps(audit, indent=2), encoding="utf-8"
)
print(json.dumps(audit, indent=2))
