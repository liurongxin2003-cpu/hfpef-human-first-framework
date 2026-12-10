#!/usr/bin/env python3
"""Build frozen SCP3342 donor × cell-type pseudobulks and technical QC.

The H5AD count layer is streamed in bounded CSR row blocks. This script does
not fit a disease model and does not materialize the nucleus × gene matrix.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


CELL_TYPES = ["Cardiomyocyte", "Endothelial1", "Fibroblast", "Macrophage", "Pericyte"]
COUNT_LAYER = "raw_count_cellranger"


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True, type=Path)
    p.add_argument("--coverage", required=True, type=Path)
    p.add_argument("--output-root", required=True, type=Path)
    p.add_argument("--manifest", required=True, type=Path)
    p.add_argument("--block-rows", type=int, default=256)
    return p.parse_args()


def main():
    args = parse_args()
    out = args.output_root
    pb_dir = out / "pseudobulk"
    qc_dir = out / "qc"
    src_dir = out / "figure_source"
    for directory in (pb_dir, qc_dir, src_dir):
        directory.mkdir(parents=True, exist_ok=True)

    coverage = pd.read_csv(args.coverage, sep="\t", dtype={"donor_id": str})
    frozen = coverage[coverage["original_cell_type"].isin(CELL_TYPES)].copy()
    if len(frozen) != 43 * len(CELL_TYPES):
        raise ValueError(f"Expected 215 frozen coverage rows, observed {len(frozen)}")
    if not frozen.groupby("original_cell_type")["celltype_eligibility"].first().eq("ELIGIBLE").all():
        raise ValueError("At least one requested cell type is not frozen ELIGIBLE")
    frozen["included"] = frozen["donor_celltype_eligible"].astype(str).str.lower().eq("true")

    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        obs = adata.obs.copy()
        var = adata.var.copy()
        gene_symbols = np.asarray(adata.var_names.astype(str))
        gene_ids = var["gene_ids"].astype(str).to_numpy()
        n_genes = adata.n_vars
        if not pd.Index(gene_symbols).is_unique:
            raise ValueError("SCP3342 var_names are not unique")
        umap = np.asarray(adata.obsm["X_umap"])
    finally:
        adata.file.close()

    sample_rows = {}
    counts = {}
    donor_to_row = {}
    for cell_type in CELL_TYPES:
        included = frozen[(frozen["original_cell_type"] == cell_type) & frozen["included"]].copy()
        included = included.sort_values(["original_disease", "donor_id"])
        donors = included["donor_id"].astype(str).tolist()
        sample_rows[cell_type] = included
        donor_to_row[cell_type] = {donor: i for i, donor in enumerate(donors)}
        counts[cell_type] = np.zeros((len(donors), n_genes), dtype=np.int64)

    obs_donor = obs["donor_id"].astype(str).to_numpy()
    obs_celltype = obs["original_cell_type"].astype(str).to_numpy()
    n_obs = len(obs)

    with h5py.File(args.h5ad, "r") as h5:
        group = h5[f"layers/{COUNT_LAYER}"]
        indptr = np.asarray(group["indptr"][:], dtype=np.int64)
        data_ds = group["data"]
        indices_ds = group["indices"]
        for row_start in range(0, n_obs, args.block_rows):
            row_end = min(n_obs, row_start + args.block_rows)
            data_start = int(indptr[row_start])
            data_end = int(indptr[row_end])
            local_ptr = indptr[row_start : row_end + 1] - data_start
            block_data = np.rint(np.asarray(data_ds[data_start:data_end])).astype(np.int64)
            block_indices = np.asarray(indices_ds[data_start:data_end], dtype=np.int32)
            x_block = sparse.csr_matrix(
                (block_data, block_indices, local_ptr), shape=(row_end - row_start, n_genes)
            )
            block_donors = obs_donor[row_start:row_end]
            block_celltypes = obs_celltype[row_start:row_end]
            for cell_type in CELL_TYPES:
                positions = np.flatnonzero(block_celltypes == cell_type)
                if positions.size == 0:
                    continue
                valid_positions = []
                group_rows = []
                row_map = donor_to_row[cell_type]
                for position in positions:
                    donor = block_donors[position]
                    if donor in row_map:
                        valid_positions.append(int(position))
                        group_rows.append(row_map[donor])
                if not valid_positions:
                    continue
                indicator = sparse.csr_matrix(
                    (
                        np.ones(len(valid_positions), dtype=np.int64),
                        (np.asarray(group_rows), np.asarray(valid_positions)),
                    ),
                    shape=(counts[cell_type].shape[0], row_end - row_start),
                )
                counts[cell_type] += (indicator @ x_block).toarray().astype(np.int64)

    manifest_parts = []
    qc_parts = []
    validation = {
        "formal_disease_model_fitted": False,
        "count_layer": COUNT_LAYER,
        "block_rows": args.block_rows,
        "n_genes": int(n_genes),
        "cell_types": {},
    }
    gene_annotation = pd.DataFrame({"gene_symbol": gene_symbols, "gene_id": gene_ids})
    gene_annotation.to_csv(pb_dir / "SCP3342_gene_annotation.tsv.gz", sep="\t", index=False, compression="gzip")

    for cell_type in CELL_TYPES:
        included = sample_rows[cell_type].copy()
        matrix = counts[cell_type]
        donors = included["donor_id"].astype(str).tolist()
        library_sizes = matrix.sum(axis=1)
        detected_genes = (matrix > 0).sum(axis=1)
        expected = included["total_counts"].astype(np.int64).to_numpy()
        if not np.array_equal(library_sizes, expected):
            delta = library_sizes - expected
            raise ValueError(f"Coverage total mismatch for {cell_type}; max abs delta={np.abs(delta).max()}")

        count_frame = pd.DataFrame(matrix.T, columns=donors)
        count_frame.insert(0, "gene_id", gene_ids)
        count_frame.insert(0, "gene_symbol", gene_symbols)
        count_frame.to_csv(
            pb_dir / f"{cell_type}_pseudobulk_counts.tsv.gz", sep="\t", index=False, compression="gzip"
        )

        included["sample_id"] = cell_type + "__" + included["donor_id"].astype(str)
        included["library_size"] = library_sizes
        included["expressed_genes"] = detected_genes
        included["exclusion_reason"] = ""
        qc_parts.append(
            included[
                [
                    "sample_id",
                    "donor_id",
                    "original_disease",
                    "sex",
                    "biosample_id",
                    "original_cell_type",
                    "nuclei_number",
                    "library_size",
                    "expressed_genes",
                ]
            ]
        )

        all_rows = frozen[frozen["original_cell_type"] == cell_type].copy()
        all_rows["sample_id"] = cell_type + "__" + all_rows["donor_id"].astype(str)
        size_map = dict(zip(donors, library_sizes))
        gene_map = dict(zip(donors, detected_genes))
        all_rows["library_size"] = all_rows["donor_id"].map(size_map).fillna(0).astype(np.int64)
        all_rows["expressed_genes"] = all_rows["donor_id"].map(gene_map).fillna(0).astype(int)
        all_rows["exclusion_reason"] = np.where(
            all_rows["included"], "", "FROZEN_" + all_rows["coverage_status"].astype(str)
        )
        manifest_parts.append(all_rows)
        validation["cell_types"][cell_type] = {
            "included_samples": int(len(included)),
            "hfpef_donors": int((included["original_disease"] == "hfpef").sum()),
            "control_donors": int((included["original_disease"] == "control").sum()),
            "excluded_combinations": int((~all_rows["included"]).sum()),
            "total_library_size": int(library_sizes.sum()),
            "minimum_library_size": int(library_sizes.min()),
            "maximum_library_size": int(library_sizes.max()),
        }

    manifest = pd.concat(manifest_parts, ignore_index=True)
    manifest = manifest[
        [
            "sample_id",
            "donor_id",
            "original_disease",
            "sex",
            "biosample_id",
            "original_cell_type",
            "nuclei_number",
            "total_counts",
            "coverage_status",
            "included",
            "library_size",
            "expressed_genes",
            "exclusion_reason",
            "rule_version",
        ]
    ].sort_values(["original_cell_type", "original_disease", "donor_id"])
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.manifest, sep="\t", index=False)

    qc = pd.concat(qc_parts, ignore_index=True).sort_values(
        ["original_cell_type", "original_disease", "donor_id"]
    )
    qc.to_csv(qc_dir / "pseudobulk_qc_metrics.tsv", sep="\t", index=False)
    excluded = manifest[~manifest["included"]].copy()
    excluded.to_csv(qc_dir / "sample_exclusion_audit.tsv", sep="\t", index=False)

    umap_frame = pd.DataFrame(
        {
            "umap1": umap[:, 0],
            "umap2": umap[:, 1],
            "donor_id": obs["donor_id"].astype(str).to_numpy(),
            "original_disease": obs["original_disease"].astype(str).to_numpy(),
            "sex": obs["sex"].astype(str).to_numpy(),
            "biosample_id": obs["biosample_id"].astype(str).to_numpy(),
            "original_cell_type": obs["original_cell_type"].astype(str).to_numpy(),
        }
    )
    umap_frame.to_csv(src_dir / "SCP3342_umap_source.tsv.gz", sep="\t", index=False, compression="gzip")
    (qc_dir / "pseudobulk_build_audit.json").write_text(
        json.dumps(validation, indent=2), encoding="utf-8"
    )
    print(json.dumps(validation, indent=2))


if __name__ == "__main__":
    main()
