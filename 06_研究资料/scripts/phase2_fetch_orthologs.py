#!/usr/bin/env python3
"""Fetch frozen Ensembl 115 human-mouse homology and build Phase 2 coverage gates."""

from __future__ import annotations

import io
import json
import time
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(".")
RESULTS = ROOT / "results" / "phase2"
PREFLIGHT = RESULTS / "preflight"
PREFLIGHT.mkdir(parents=True, exist_ok=True)
SOURCE_URL = "https://sep2025.archive.ensembl.org/biomart/martservice"
RELEASE = "Ensembl 115 (September 2025 archive)"
ATTRIBUTES = [
    ("ensembl_gene_id", "human_gene_id"),
    ("external_gene_name", "human_gene_symbol"),
    ("mmusculus_homolog_ensembl_gene", "mouse_gene_id"),
    ("mmusculus_homolog_associated_gene_name", "mouse_gene_symbol"),
    ("mmusculus_homolog_orthology_type", "orthology_type"),
    ("mmusculus_homolog_orthology_confidence", "orthology_confidence"),
    ("mmusculus_homolog_perc_id", "human_identity_percent"),
    ("mmusculus_homolog_perc_id_r1", "mouse_identity_percent"),
]


def genes(value: object) -> set[str]:
    if pd.isna(value) or not str(value):
        return set()
    return {x for x in str(value).split(";") if x}


def xml_query() -> str:
    attrs = "".join(f'<Attribute name="{name}" />' for name, _ in ATTRIBUTES)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="0" '
        'count="" datasetConfigVersion="0.6">'
        '<Dataset name="hsapiens_gene_ensembl" interface="default">'
        f'{attrs}</Dataset></Query>'
    )


def fetch() -> pd.DataFrame:
    query = xml_query()
    last_error = None
    for attempt in range(1, 4):
        try:
            response = requests.post(SOURCE_URL, data={"query": query}, timeout=180)
            response.raise_for_status()
            if response.text.startswith("Query ERROR"):
                raise RuntimeError(response.text[:1000])
            frame = pd.read_csv(io.StringIO(response.text), sep="\t", header=None,
                                names=[label for _, label in ATTRIBUTES], dtype=str)
            if len(frame) < 10000:
                raise RuntimeError(f"Unexpectedly small BioMart response: {len(frame)} rows")
            frame.to_csv(PREFLIGHT / "ensembl115_human_mouse_homology_raw.tsv.gz", sep="\t",
                         index=False, compression="gzip")
            return frame
        except Exception as exc:
            last_error = exc
            time.sleep(attempt * 2)
    raise RuntimeError(f"Ensembl BioMart fetch failed after 3 attempts: {last_error}")


def classify_symbol(symbol: str, raw: pd.DataFrame) -> dict:
    rows = raw[raw.human_gene_symbol.eq(symbol)].drop_duplicates().copy()
    if rows.empty:
        return {
            "human_gene_symbol": symbol, "human_gene_ids": "", "mouse_gene_ids": "",
            "mouse_gene_symbols": "", "orthology_types": "", "mapping_status": "UNMAPPED",
            "one_to_one_status": False, "unmapped": True, "one_to_many": False,
            "many_to_many": False, "duplicate_resolution": "NO_BIOMART_SYMBOL_MATCH",
            "quarantine_reason": "UNMAPPED",
        }
    human_ids = sorted(set(rows.human_gene_id.dropna()) - {""})
    mouse_ids = sorted(set(rows.mouse_gene_id.dropna()) - {""})
    mouse_symbols = sorted(set(rows.mouse_gene_symbol.dropna()) - {""})
    types = sorted(set(rows.orthology_type.dropna()) - {""})
    is_one = (
        len(human_ids) == 1 and len(mouse_ids) == 1 and len(mouse_symbols) == 1
        and types == ["ortholog_one2one"]
    )
    if is_one:
        status, reason = "ONE_TO_ONE", "NONE"
    elif "ortholog_many2many" in types:
        status, reason = "MANY_TO_MANY", "ENSEMBL_MANY_TO_MANY"
    elif "ortholog_one2many" in types or len(mouse_ids) > 1 or len(mouse_symbols) > 1:
        status, reason = "ONE_TO_MANY", "MULTIPLE_MOUSE_TARGETS"
    elif len(human_ids) > 1:
        status, reason = "MULTIPLE_HUMAN_IDS", "SYMBOL_MAPS_TO_MULTIPLE_HUMAN_IDS"
    else:
        status, reason = "QUARANTINED_OTHER", "INCOMPLETE_OR_NON_UNIQUE_HOMOLOGY"
    return {
        "human_gene_symbol": symbol,
        "human_gene_ids": ";".join(human_ids),
        "mouse_gene_ids": ";".join(mouse_ids),
        "mouse_gene_symbols": ";".join(mouse_symbols),
        "orthology_types": ";".join(types),
        "mapping_status": status,
        "one_to_one_status": is_one,
        "unmapped": len(mouse_ids) == 0,
        "one_to_many": status == "ONE_TO_MANY",
        "many_to_many": status == "MANY_TO_MANY",
        "duplicate_resolution": "EXACT_DUPLICATE_ROWS_COLLAPSED;BIOLOGICAL_MULTIMAPPING_QUARANTINED",
        "quarantine_reason": reason,
    }


def main() -> None:
    modules = pd.read_csv(ROOT / "metadata" / "HFpEF_projection_modules_v1.tsv", sep="\t")
    universe = sorted(set().union(*(genes(x) for x in modules.extended_genes)))
    raw = fetch()
    mapping = pd.DataFrame([classify_symbol(symbol, raw) for symbol in universe])

    # Quarantine reciprocal symbol collisions even when Ensembl labels rows one-to-one.
    one = mapping[mapping.one_to_one_status].copy()
    collisions = set(one[one.mouse_gene_symbols.duplicated(keep=False)].mouse_gene_symbols)
    if collisions:
        mask = mapping.mouse_gene_symbols.isin(collisions) & mapping.one_to_one_status
        mapping.loc[mask, "mapping_status"] = "DUPLICATE_MOUSE_SYMBOL_COLLISION"
        mapping.loc[mask, "one_to_one_status"] = False
        mapping.loc[mask, "quarantine_reason"] = "MULTIPLE_HUMAN_SYMBOLS_SHARE_MOUSE_SYMBOL"

    mapping.insert(0, "source", "Ensembl BioMart")
    mapping.insert(1, "release_version", RELEASE)
    mapping.insert(2, "source_url", SOURCE_URL)
    mapping.to_csv(ROOT / "metadata" / "HFpEF_human_mouse_ortholog_map_v1.tsv", sep="\t", index=False)

    map_by_human = mapping.set_index("human_gene_symbol")
    platform_genes = {}
    for dataset in ("GSE245034", "GSE249409", "GSE236584"):
        table = pd.read_csv(PREFLIGHT / "counts_formal_contrasts" / f"{dataset}_formal_counts.tsv.gz",
                            sep="\t", usecols=["mouse_gene_symbol"])
        platform_genes[dataset] = set(table.mouse_gene_symbol.dropna().astype(str))

    coverage_rows = []
    for module in modules.itertuples():
        core = genes(module.core_genes)
        extended = genes(module.extended_genes)
        mapped_core_rows = map_by_human.loc[sorted(core & set(map_by_human.index))]
        mapped_ext_rows = map_by_human.loc[sorted(extended & set(map_by_human.index))]
        core_one = mapped_core_rows[mapped_core_rows.one_to_one_status]
        ext_one = mapped_ext_rows[mapped_ext_rows.one_to_one_status]
        core_mouse = set(core_one.mouse_gene_symbols)
        ext_mouse = set(ext_one.mouse_gene_symbols)
        tier = (
            "PRIMARY" if module.module_status == "PROJECTION_READY"
            else "SECONDARY" if module.module_status == "SINGLETON_VALID"
            else "PROHIBITED"
        )
        for dataset, measured in platform_genes.items():
            measured_core = core_mouse & measured
            measured_ext = ext_mouse & measured
            n_core = len(core)
            map_cov = len(core_one) / n_core if n_core else 0.0
            platform_cov = len(measured_core) / n_core if n_core else 0.0
            if len(core_one) >= 15 and map_cov >= 0.60 and len(measured_core) >= 15 and platform_cov >= 0.60:
                status = "ORTHOLOG_PASS"
            elif len(core_one) >= 10 and map_cov >= 0.40 and len(measured_core) >= 10 and platform_cov >= 0.40:
                status = "ORTHOLOG_WEAK"
            else:
                status = "ORTHOLOG_FAIL"
            coverage_rows.append({
                "module_id": module.module_id, "module_projection_tier": tier,
                "module_status": module.module_status, "cell_type": module.cell_type,
                "direction": module.direction, "dataset": dataset,
                "human_core_gene_count": n_core,
                "one_to_one_mapped_core_gene_count": len(core_one),
                "one_to_one_mapped_core_genes_human": ";".join(sorted(core_one.index)),
                "one_to_one_mapped_core_genes_mouse": ";".join(sorted(core_mouse)),
                "ortholog_core_coverage": map_cov,
                "platform_measured_core_gene_count": len(measured_core),
                "platform_measured_core_genes_mouse": ";".join(sorted(measured_core)),
                "platform_core_coverage_of_human": platform_cov,
                "human_extended_gene_count": len(extended),
                "one_to_one_mapped_extended_gene_count": len(ext_one),
                "ortholog_extended_coverage": len(ext_one) / len(extended) if extended else 0.0,
                "platform_measured_extended_gene_count": len(measured_ext),
                "platform_extended_coverage_of_human": len(measured_ext) / len(extended) if extended else 0.0,
                "coverage_status": status,
                "formal_projection_allowed": tier in {"PRIMARY", "SECONDARY"} and status == "ORTHOLOG_PASS",
                "coverage_rule_version": "HFpEF_phase2_method_implementation_lock_v1",
            })
    coverage = pd.DataFrame(coverage_rows)
    coverage.to_csv(ROOT / "metadata" / "HFpEF_module_ortholog_coverage_v1.tsv", sep="\t", index=False)
    summary = {
        "source": "Ensembl BioMart", "release": RELEASE, "source_url": SOURCE_URL,
        "raw_biomart_rows": len(raw), "human_module_gene_universe": len(universe),
        "mapping_status_counts": mapping.mapping_status.value_counts().to_dict(),
        "coverage_status_counts": coverage.groupby(["module_projection_tier", "coverage_status"]).size().to_dict(),
        "formal_mouse_disease_effect_fitted": False,
    }
    with open(PREFLIGHT / "ortholog_mapping_audit_v1.json", "w", encoding="utf-8") as handle:
        json.dump({**summary, "coverage_status_counts": {f"{a}:{b}": int(n) for (a, b), n in summary["coverage_status_counts"].items()}},
                  handle, indent=2)
    print(json.dumps({**summary, "coverage_status_counts": {f"{a}:{b}": int(n) for (a, b), n in summary["coverage_status_counts"].items()}}, indent=2))


if __name__ == "__main__":
    main()
