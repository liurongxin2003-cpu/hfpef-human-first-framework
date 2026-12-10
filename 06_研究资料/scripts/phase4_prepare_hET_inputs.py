#!/usr/bin/env python3
"""Download and audit GSE329125, freeze probe collapse and module coverage; no contrasts."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed/phase4_hET"
PREFLIGHT = ROOT / "results/phase4/preflight"
DATA.mkdir(parents=True, exist_ok=True)
PREFLIGHT.mkdir(parents=True, exist_ok=True)

MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329125/matrix/GSE329125_series_matrix.txt.gz"
GPL_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21185&targ=self&view=full&form=text"
MATRIX_FILE = DATA / "GSE329125_series_matrix.txt.gz"
GPL_FILE = DATA / "GPL21185_self_full.soft.txt.gz"


def download(url: str, path: Path) -> None:
    if path.exists() and path.stat().st_size > 1000:
        return
    response = requests.get(url, timeout=180)
    response.raise_for_status()
    if path.suffix == ".gz" and not response.content.startswith(b"\x1f\x8b"):
        with gzip.open(path, "wb") as handle:
            handle.write(response.content)
    else:
        path.write_bytes(response.content)


def parse_meta_values(line: str) -> list[str]:
    return next(csv.reader([line], delimiter="\t"))[1:]


download(MATRIX_URL, MATRIX_FILE)
download(GPL_URL, GPL_FILE)

with gzip.open(MATRIX_FILE, "rt", encoding="utf-8", errors="replace") as handle:
    matrix_lines = handle.read().splitlines()

meta: dict[str, list[str]] = {}
for line in matrix_lines:
    if line.startswith("!Sample_title"):
        meta["title"] = parse_meta_values(line)
    elif line.startswith("!Sample_geo_accession"):
        meta["gsm"] = parse_meta_values(line)
    elif line.startswith("!Sample_platform_id"):
        meta["platform"] = parse_meta_values(line)
    elif line.startswith("!Sample_source_name_ch1"):
        meta["source"] = parse_meta_values(line)

begin = matrix_lines.index("!series_matrix_table_begin")
end = matrix_lines.index("!series_matrix_table_end")
matrix_text = "\n".join(matrix_lines[begin + 1:end])
probe_expression = pd.read_csv(io.StringIO(matrix_text), sep="\t", quotechar='"')
probe_expression = probe_expression.rename(columns={probe_expression.columns[0]: "probe_id"})
sample_columns = probe_expression.columns[1:].tolist()
if sample_columns != meta["gsm"]:
    raise RuntimeError("Series-matrix expression columns do not match GEO accessions")
values = probe_expression[sample_columns].to_numpy(float)
if not np.isfinite(values).all():
    raise RuntimeError("Series matrix contains non-finite values")

groups = []
replicates = []
for title in meta["title"]:
    rep = int(re.search(r"#(\d+)", title).group(1))
    if title.startswith("Ctrl"):
        group = "CTRL"
    elif title.startswith("Fibro"):
        group = "FIBRO"
    elif title.startswith("HFpEF+SGLT2i"):
        group = "HFPEF_SGLT2I"
    elif title.startswith("HFpEF"):
        group = "HFPEF"
    else:
        raise RuntimeError(f"Unexpected sample title: {title}")
    groups.append(group)
    replicates.append(rep)

manifest = pd.DataFrame({
    "dataset": "GSE329125",
    "sample_id": meta["gsm"],
    "geo_accession": meta["gsm"],
    "sample_title": meta["title"],
    "group": groups,
    "biological_replicate": replicates,
    "platform": meta["platform"],
    "organism": "Homo sapiens",
    "system": "mixed human engineered cardiac tissue",
    "composition": "hiPS-CM+hiPS-Epi+HUVEC",
    "expression_field": "Normalized signal intensity",
    "normalization_action": "USE_AS_PROCESSED_NO_RENORMALIZATION",
    "biological_unit": "independent_hEHT_sample",
})
manifest.to_csv(ROOT / "metadata/HFpEF_hET_sample_manifest_v1.tsv", sep="\t", index=False)

with gzip.open(GPL_FILE, "rt", encoding="utf-8", errors="replace") as handle:
    gpl_lines = handle.read().splitlines()
gpl_begin = gpl_lines.index("!platform_table_begin")
gpl_end = gpl_lines.index("!platform_table_end")
gpl = pd.read_csv(io.StringIO("\n".join(gpl_lines[gpl_begin + 1:gpl_end])), sep="\t", dtype=str)
gpl = gpl.rename(columns={"ID": "probe_id"})
gpl = gpl.merge(probe_expression[["probe_id"]], on="probe_id", how="right", validate="one_to_one")

mean_by_probe = pd.Series(values.mean(axis=1), index=probe_expression.probe_id)
var_by_probe = pd.Series(values.var(axis=1, ddof=1), index=probe_expression.probe_id)
gpl["mean_expression_12_samples"] = gpl.probe_id.map(mean_by_probe)
gpl["variance_12_samples"] = gpl.probe_id.map(var_by_probe)
gpl["gene_symbol_original"] = gpl.get("GENE_SYMBOL", pd.Series(index=gpl.index, dtype=object)).fillna("").str.strip()

def symbols(value: str) -> list[str]:
    if not value:
        return []
    return sorted({x.strip().upper() for x in re.split(r"\s*(?:///|//|;|\|)\s*", value) if x.strip()})

symbol_lists = gpl.gene_symbol_original.map(symbols)
gpl["mapping_multiplicity"] = symbol_lists.map(len)
gpl["mapped_gene_symbol"] = symbol_lists.map(lambda x: x[0] if len(x) == 1 else "")
gpl["mapping_status"] = np.select(
    [gpl.mapping_multiplicity.eq(0), gpl.mapping_multiplicity.eq(1), gpl.mapping_multiplicity.gt(1)],
    ["UNMAPPED", "UNIQUE_GENE", "AMBIGUOUS_MULTI_GENE"],
    default="UNMAPPED",
)
gpl["control_type"] = gpl.get("CONTROL_TYPE", "").fillna("")
gpl.loc[~gpl.control_type.str.upper().eq("FALSE"), "mapping_status"] = "CONTROL_PROBE"
gpl["eligible_for_gene_collapse"] = gpl.mapping_status.eq("UNIQUE_GENE")
gpl["selected_for_gene"] = False
gpl["within_gene_probe_rank"] = pd.Series(pd.NA, index=gpl.index, dtype="Int64")

eligible = gpl.loc[gpl.eligible_for_gene_collapse].copy()
eligible = eligible.sort_values(
    ["mapped_gene_symbol", "mean_expression_12_samples", "variance_12_samples", "probe_id"],
    ascending=[True, False, False, True],
)
eligible["within_gene_probe_rank"] = eligible.groupby("mapped_gene_symbol").cumcount() + 1
rank_map = eligible.set_index("probe_id")["within_gene_probe_rank"]
gpl["within_gene_probe_rank"] = gpl.probe_id.map(rank_map).astype("Int64")
selected_probes = set(eligible.loc[eligible.within_gene_probe_rank.eq(1), "probe_id"])
gpl.loc[gpl.probe_id.isin(selected_probes), "selected_for_gene"] = True
gpl["collapse_rule"] = np.where(
    gpl.eligible_for_gene_collapse,
    "HIGHEST_12_SAMPLE_MEAN_THEN_VARIANCE_THEN_PROBE_ID",
    "NOT_ELIGIBLE_UNIQUE_GENE_MAPPING_REQUIRED",
)

probe_map_cols = [
    "probe_id", "gene_symbol_original", "mapped_gene_symbol", "LOCUSLINK_ID", "ENSEMBL_ID",
    "control_type", "mapping_multiplicity", "mapping_status", "mean_expression_12_samples",
    "variance_12_samples", "eligible_for_gene_collapse", "within_gene_probe_rank",
    "selected_for_gene", "collapse_rule",
]
for col in probe_map_cols:
    if col not in gpl:
        gpl[col] = ""
gpl[probe_map_cols].to_csv(ROOT / "metadata/HFpEF_hET_probe_gene_map_v1.tsv", sep="\t", index=False)

selected = gpl.loc[gpl.selected_for_gene, ["probe_id", "mapped_gene_symbol"]]
gene_expression = selected.merge(probe_expression, on="probe_id", how="inner", validate="one_to_one")
gene_expression = gene_expression.rename(columns={"mapped_gene_symbol": "human_gene_symbol"})
gene_expression.to_csv(PREFLIGHT / "GSE329125_selected_gene_expression_v1.tsv.gz", sep="\t", index=False, compression="gzip")

core = pd.read_csv(ROOT / "metadata/HFpEF_module_gene_membership_v1.tsv", sep="\t")
module_ids = ["HFPM_CM_DOWN_014", "HFPM_EC1_DOWN_008"]
core = core.loc[core.module_id.isin(module_ids) & core.membership_type.eq("CORE")].copy()
measured_genes = set(gene_expression.human_gene_symbol)
coverage_rows = []
for module_id in module_ids:
    genes = sorted(core.loc[core.module_id.eq(module_id), "gene"].str.upper().unique())
    mapped = sorted(set(genes) & measured_genes)
    fraction = len(mapped) / len(genes)
    if len(mapped) >= 15 and fraction >= 0.60:
        status = "HET_COVERAGE_PASS"
    elif len(mapped) >= 10 and fraction >= 0.40:
        status = "HET_COVERAGE_WEAK"
    else:
        status = "HET_NOT_EVALUABLE"
    coverage_rows.append({
        "module_id": module_id,
        "total_frozen_core_genes": len(genes),
        "platform_uniquely_mapped_core_genes": len(mapped),
        "measured_core_genes": len(mapped),
        "coverage_fraction": fraction,
        "measured_core_gene_symbols": ";".join(mapped),
        "coverage_status": status,
        "coverage_rule_version": "HFpEF_phase4_method_implementation_lock_v1",
        "formal_contrast_accessed": False,
    })
coverage = pd.DataFrame(coverage_rows)
coverage.to_csv(ROOT / "metadata/HFpEF_hET_module_coverage_v1.tsv", sep="\t", index=False)

sample_quantiles = pd.DataFrame({
    "sample_id": sample_columns,
    "minimum": np.min(values, axis=0),
    "q01": np.quantile(values, 0.01, axis=0),
    "q25": np.quantile(values, 0.25, axis=0),
    "median": np.median(values, axis=0),
    "q75": np.quantile(values, 0.75, axis=0),
    "q99": np.quantile(values, 0.99, axis=0),
    "maximum": np.max(values, axis=0),
})
sample_quantiles.to_csv(PREFLIGHT / "GSE329125_expression_scale_audit_v1.tsv", sep="\t", index=False)

audit = {
    "series": "GSE329125",
    "platform": "GPL21185 Agilent-072363 SurePrint G3 Human GE v3 8x60K",
    "series_matrix_url": MATRIX_URL,
    "platform_url": GPL_URL,
    "series_matrix_sha256": hashlib.sha256(MATRIX_FILE.read_bytes()).hexdigest(),
    "platform_soft_sha256": hashlib.sha256(GPL_FILE.read_bytes()).hexdigest(),
    "samples": len(sample_columns),
    "group_counts": manifest.group.value_counts().sort_index().to_dict(),
    "probe_rows": len(probe_expression),
    "selected_unique_human_genes": len(gene_expression),
    "expression_minimum": float(values.min()),
    "expression_maximum": float(values.max()),
    "expression_contains_negative_values": bool((values < 0).any()),
    "expression_field": "Normalized signal intensity",
    "normalization_action": "USE_AS_PROCESSED_NO_RENORMALIZATION",
    "biological_replicates_per_group": 3,
    "formal_group_contrast_fitted": False,
    "GSE249412_accessed": False,
}
(PREFLIGHT / "GSE329125_input_audit_v1.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
print(json.dumps({"audit": audit, "coverage": coverage.to_dict(orient="records")}, indent=2))
