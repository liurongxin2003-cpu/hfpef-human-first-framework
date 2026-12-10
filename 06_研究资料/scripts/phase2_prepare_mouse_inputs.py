#!/usr/bin/env python3
"""Phase 2 mouse preflight: manifests, header audit and count QC only."""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(".")
DATA = ROOT / "data" / "processed" / "phase2_mouse"
RESULTS = ROOT / "results" / "phase2"
PREFLIGHT = RESULTS / "preflight"
CLEAN = PREFLIGHT / "counts_formal_contrasts"
PREFLIGHT.mkdir(parents=True, exist_ok=True)
CLEAN.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_series_metadata(path: Path) -> dict[str, list[str]]:
    wanted = {
        "!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1",
        "!Sample_characteristics_ch1", "!Sample_description",
    }
    out: dict[str, list[list[str]]] = {key: [] for key in wanted}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            key = line.split("\t", 1)[0]
            if key in wanted:
                values = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                out[key].append(values)
    return out


def qc_counts(dataset: str, counts: pd.DataFrame, manifest: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for sample in manifest[manifest.phase2_included].itertuples():
        values = counts[sample.matrix_column].to_numpy(dtype=float)
        deviation = np.abs(values - np.rint(values))
        rows.append({
            "dataset": dataset,
            "sample_id": sample.sample_id,
            "matrix_column": sample.matrix_column,
            "group": sample.group,
            "library_size": float(values.sum()),
            "detected_genes": int((values > 0).sum()),
            "finite": bool(np.isfinite(values).all()),
            "nonnegative": bool((values >= 0).all()),
            "integer_exact_fraction": float((deviation == 0).mean()),
            "integer_within_0_0011_fraction": float((deviation <= 0.0011).mean()),
            "maximum_integer_deviation": float(deviation.max()),
            "count_structure": (
                "INTEGER_COUNTS" if deviation.max() == 0
                else "NEAR_INTEGER_ESTIMATED_COUNTS" if deviation.max() <= 0.0011
                else "FRACTIONAL_ESTIMATED_COUNTS"
            ),
        })
    return pd.DataFrame(rows)


def aggregate_and_write(dataset: str, frame: pd.DataFrame, gene_col: str, sample_cols: list[str]) -> dict:
    work = frame[[gene_col] + sample_cols].copy()
    work[gene_col] = work[gene_col].astype(str).str.strip()
    work = work[work[gene_col].ne("") & work[gene_col].ne("nan")]
    before = len(work)
    duplicate_rows = int(work[gene_col].duplicated(keep=False).sum())
    work = work.groupby(gene_col, sort=True, as_index=False)[sample_cols].sum()
    work = work.rename(columns={gene_col: "mouse_gene_symbol"})
    work.to_csv(CLEAN / f"{dataset}_formal_counts.tsv.gz", sep="\t", index=False, compression="gzip")
    return {"rows_before": before, "duplicate_symbol_rows": duplicate_rows, "unique_symbols": len(work)}


def prepare_gse245034() -> tuple[pd.DataFrame, pd.DataFrame, dict, list[dict]]:
    dataset = "GSE245034"
    count_path = DATA / "GSE245034_TENAYA0046.counts.txt.gz"
    meta_path = DATA / "GSE245034_series_matrix.txt.gz"
    meta = read_series_metadata(meta_path)
    titles = meta["!Sample_title"][0]
    gsms = meta["!Sample_geo_accession"][0]
    sources = meta["!Sample_source_name_ch1"][0]
    characteristics = meta["!Sample_characteristics_ch1"]
    sexes = next(row for row in characteristics if all(x.lower().startswith("sex:") for x in row))
    treatments = next(row for row in characteristics if all(x.lower().startswith("treatment:") for x in row))
    title_by_animal = {title.rsplit("_", 1)[-1]: (title, gsm, source, sex, treatment)
                       for title, gsm, source, sex, treatment in zip(titles, gsms, sources, sexes, treatments)}
    header = pd.read_csv(count_path, sep="\t", nrows=0).columns.tolist()
    rows = []
    discrepancies = [{
        "dataset": dataset,
        "field": "sex",
        "source_a": "Phase0 dataset manifest",
        "value_a": "male",
        "source_b": "official GEO series matrix",
        "value_b": "Female for all 38 samples",
        "resolution": "Use official GEO series matrix; sex is constant and not modelled",
    }]
    for col in header[1:]:
        title, gsm, tissue, sex_text, treatment_text = title_by_animal[col]
        if title.startswith("non_failing_"):
            group, model, included, exclusion = "CONTROL", "CONTROL", True, "NONE"
        elif title.startswith("HFpEF+Veh_"):
            group, model, included, exclusion = "HFPEF", "HFD_LNAME", True, "NONE"
        elif "TYA-018" in title:
            group, model, included, exclusion = "HFPEF_TYA018", "HFD_LNAME", False, "PROHIBITED_TREATMENT_PHASE2"
        elif "SGLT2i" in title:
            group, model, included, exclusion = "HFPEF_EMPAGLIFLOZIN", "HFD_LNAME", False, "PROHIBITED_TREATMENT_PHASE2"
        else:
            raise RuntimeError(f"Unrecognized GSE245034 title: {title}")
        rows.append({
            "dataset": dataset, "sample_id": f"{dataset}_{col}", "animal_id": col,
            "geo_accession": gsm, "geo_accession_status": "RESOLVED", "matrix_column": col,
            "group": group, "model": model, "sex": sex_text.split(":", 1)[1].strip().lower(),
            "tissue": tissue, "treatment_metadata": treatment_text.split(":", 1)[1].strip(),
            "phase2_included": included, "phase2_exclusion_reason": exclusion,
            "sample_independence": "INDEPENDENT_ANIMAL_WITHIN_DATASET",
            "cross_dataset_independence": "DISTINCT_FROM_GSE249409_AND_GSE236584",
            "group_assignment_source": "GEO_TITLE_PLUS_MATRIX_HEADER",
            "metadata_discrepancy": "PHASE0_SEX_CONFLICT" if sex_text.lower().endswith("female") else "NONE",
        })
    manifest = pd.DataFrame(rows)
    allowed_cols = manifest[manifest.phase2_included].matrix_column.tolist()
    counts = pd.read_csv(count_path, sep="\t", usecols=[header[0]] + allowed_cols)
    qc = qc_counts(dataset, counts, manifest)
    aggregation = aggregate_and_write(dataset, counts, header[0], allowed_cols)
    audit = {"count_file": str(count_path), "count_file_sha256": sha256(count_path),
             "matrix_columns_total": len(header) - 1, "formal_columns": len(allowed_cols), **aggregation}
    return manifest, qc, audit, discrepancies


def prepare_gse249409() -> tuple[pd.DataFrame, pd.DataFrame, dict, list[dict]]:
    dataset = "GSE249409"
    count_path = DATA / "GSE249409_TENAYA0021.counts.txt.gz"
    meta_path = DATA / "GSE249409_series_matrix.txt.gz"
    meta = read_series_metadata(meta_path)
    titles = meta["!Sample_title"][0]
    gsms = meta["!Sample_geo_accession"][0]
    sources = meta["!Sample_source_name_ch1"][0]
    title_by_animal = {title.rsplit("_", 1)[-1]: (title, gsm, source)
                       for title, gsm, source in zip(titles, gsms, sources)}
    header = pd.read_csv(count_path, sep="\t", nrows=0).columns.tolist()
    gene_col = header[0]
    rows = []
    for col in header[1:]:
        title, gsm, tissue = title_by_animal[col]
        group = "CONTROL" if title.startswith("Control_") else "HFPEF"
        rows.append({
            "dataset": dataset, "sample_id": f"{dataset}_{col}", "animal_id": col,
            "geo_accession": gsm, "geo_accession_status": "RESOLVED", "matrix_column": col,
            "group": group, "model": "CONTROL" if group == "CONTROL" else "HFD_MTAC",
            "sex": "NOT_REPORTED_IN_GEO_SERIES_MATRIX", "tissue": tissue,
            "treatment_metadata": "Vehicle", "phase2_included": True,
            "phase2_exclusion_reason": "NONE", "sample_independence": "INDEPENDENT_ANIMAL_WITHIN_DATASET",
            "cross_dataset_independence": "DISTINCT_ANIMALS;SHARED_LAB_AND_PUBLICATION_WITH_GSE245034",
            "group_assignment_source": "GEO_TITLE_PLUS_MATRIX_HEADER", "metadata_discrepancy": "SEX_NOT_REPORTED",
        })
    manifest = pd.DataFrame(rows)
    counts = pd.read_csv(count_path, sep="\t")
    qc = qc_counts(dataset, counts, manifest)
    aggregation = aggregate_and_write(dataset, counts, gene_col, manifest.matrix_column.tolist())
    audit = {"count_file": str(count_path), "count_file_sha256": sha256(count_path),
             "matrix_columns_total": len(header) - 1, "formal_columns": len(manifest), **aggregation}
    discrepancies = [{
        "dataset": dataset, "field": "sex", "source_a": "Phase0 dataset manifest", "value_a": "male",
        "source_b": "official GEO series matrix", "value_b": "not reported",
        "resolution": "Record NOT_REPORTED; do not include sex covariate",
    }]
    return manifest, qc, audit, discrepancies


def prepare_gse236584() -> tuple[pd.DataFrame, pd.DataFrame, dict, list[dict]]:
    dataset = "GSE236584"
    count_path = DATA / "GSE236584_HFpEF_CON_bulk_RNA-seq.txt.gz"
    meta_path = DATA / "GSE236584_series_matrix.txt.gz"
    meta = read_series_metadata(meta_path)
    titles = meta["!Sample_title"][0]
    gsms = meta["!Sample_geo_accession"][0]
    descriptions = meta["!Sample_description"][-1]
    title_candidate = {}
    description_candidate = {}
    for title, gsm, desc in zip(titles, gsms, descriptions):
        title_group = "HF" if title.startswith("HFpEF") else "con"
        rep = re.search(r"replicate_(\d+)", title).group(1)
        title_candidate[f"{title_group}-{rep}"] = gsm
        description_candidate[desc] = gsm
    header = pd.read_csv(count_path, sep="\t", nrows=0).columns.tolist()
    count_cols = [col for col in header if col.startswith("Count_")]
    rows = []
    for col in count_cols:
        animal = col.replace("Count_ ", "").strip()
        group = "CONTROL" if animal.startswith("con-") else "HFPEF"
        rows.append({
            "dataset": dataset, "sample_id": f"{dataset}_{animal}", "animal_id": animal,
            "geo_accession": "UNRESOLVED_DUE_TO_GEO_CONFLICT", "geo_accession_status": "UNRESOLVED",
            "geo_accession_candidate_by_title": title_candidate.get(animal, ""),
            "geo_accession_candidate_by_description": description_candidate.get(animal, ""),
            "matrix_column": col, "group": group,
            "model": "CONTROL" if group == "CONTROL" else "HFD_LNAME",
            "sex": "male", "tissue": "Ventricular tissue after atrial removal",
            "treatment_metadata": "Normal diet/water" if group == "CONTROL" else "HFD + L-NAME 0.5 g/L",
            "phase2_included": True, "phase2_exclusion_reason": "NONE",
            "sample_independence": "INDEPENDENT_ANIMAL_WITHIN_DATASET",
            "cross_dataset_independence": "INDEPENDENT_LAB_AND_ANIMALS;SAME_MODEL_CLASS_AS_GSE245034",
            "group_assignment_source": "PROCESSED_MATRIX_COUNT_COLUMN_TOKEN",
            "metadata_discrepancy": "GEO_TITLE_DESCRIPTION_DIRECTION_CONFLICT",
        })
    manifest = pd.DataFrame(rows)
    counts = pd.read_csv(count_path, sep="\t", usecols=["symbol"] + count_cols)
    qc = qc_counts(dataset, counts, manifest)
    aggregation = aggregate_and_write(dataset, counts, "symbol", count_cols)
    audit = {"count_file": str(count_path), "count_file_sha256": sha256(count_path),
             "matrix_count_columns": len(count_cols), "fpkm_columns_ignored": len([x for x in header if x.startswith("FPKM_")]),
             "formal_columns": len(count_cols), **aggregation}
    discrepancies = [{
        "dataset": dataset, "field": "GSM-to-count-column mapping",
        "source_a": "GEO Sample_title", "value_a": "GSM7559351-56 HFpEF; GSM7559357-62 control",
        "source_b": "GEO Sample_description and processed matrix header",
        "value_b": "descriptions con-1..6 then HF-1..6; matrix counts con-1..6 then HF-1..6",
        "resolution": "Use matrix header tokens for group; retain all 12; GSM mapping unresolved with both candidates recorded",
    }]
    return manifest, qc, audit, discrepancies


def main() -> None:
    manifests, qcs, audits, discrepancies = [], [], {}, []
    for fn in (prepare_gse245034, prepare_gse249409, prepare_gse236584):
        manifest, qc, audit, issues = fn()
        manifests.append(manifest); qcs.append(qc); audits[manifest.dataset.iloc[0]] = audit; discrepancies.extend(issues)
    manifest = pd.concat(manifests, ignore_index=True, sort=False)
    qc = pd.concat(qcs, ignore_index=True, sort=False)
    manifest.to_csv(ROOT / "metadata" / "HFpEF_mouse_sample_manifest_v1.tsv", sep="\t", index=False)
    qc.to_csv(PREFLIGHT / "mouse_count_qc_v1.tsv", sep="\t", index=False)
    pd.DataFrame(discrepancies).to_csv(PREFLIGHT / "mouse_metadata_discrepancy_log_v1.tsv", sep="\t", index=False)
    with open(PREFLIGHT / "mouse_processed_header_audit_v1.json", "w", encoding="utf-8") as handle:
        json.dump({"formal_disease_effect_fitted": False, "datasets": audits}, handle, indent=2)
    print(json.dumps({
        "manifest_rows": len(manifest), "formal_samples": int(manifest.phase2_included.sum()),
        "formal_by_dataset_group": {
            f"{dataset}:{group}": int(n)
            for (dataset, group), n in manifest[manifest.phase2_included].groupby(["dataset", "group"]).size().items()
        },
        "discrepancies": len(discrepancies), "formal_disease_effect_fitted": False,
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
