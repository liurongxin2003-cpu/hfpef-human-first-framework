#!/usr/bin/env python3
"""Condense frozen human Phase 1 pathways into deterministic human-only modules."""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import networkx as nx
import pandas as pd


ROOT = Path(".")
CATALOG_PATH = ROOT / "metadata" / "HFpEF_human_program_catalog_v1.tsv"
LOO_PATH = ROOT / "metadata" / "HFpEF_LOO_stability_v1.tsv"
OUT_META = ROOT / "metadata"
OUT = ROOT / "results" / "phase15"
SOURCE = OUT / "figure_source"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE.mkdir(parents=True, exist_ok=True)

EDGE_JACCARD = 0.10
EDGE_MIN_OVERLAP = 5
CORE_FREQUENCY = 0.50
CORE_MIN_COUNT_MULTI = 2
CELL_ORDER = ["Cardiomyocyte", "Endothelial1", "Fibroblast", "Macrophage", "Pericyte"]
CELL_CODE = {
    "Cardiomyocyte": "CM",
    "Endothelial1": "EC1",
    "Fibroblast": "FB",
    "Macrophage": "MAC",
    "Pericyte": "PC",
}
DIRECTION_ORDER = ["DOWN", "UP"]


def parse_genes(value: object) -> frozenset[str]:
    if pd.isna(value):
        return frozenset()
    return frozenset(x.strip() for x in str(value).split(";") if x.strip())


def clean_label(pathway: str) -> str:
    for prefix in ("HALLMARK_", "REACTOME_"):
        if pathway.startswith(prefix):
            pathway = pathway[len(prefix):]
            break
    return pathway.replace("_", " ").title()


def load_frozen_representatives() -> pd.DataFrame:
    catalog = pd.read_csv(CATALOG_PATH, sep="\t", low_memory=False)
    loo = pd.read_csv(LOO_PATH, sep="\t", usecols=["program_id", "stability_classification"], low_memory=False)
    loo_status = loo.drop_duplicates().groupby("program_id")["stability_classification"].agg(lambda x: ";".join(sorted(set(x))))
    reps = catalog[
        catalog["stability_classification"].eq("ROBUST")
        & catalog["redundancy_representative"].eq(True)
        & catalog["phase2_status"].eq("ELIGIBLE_PENDING_ORTHOLOG_COVERAGE")
    ].copy()
    if len(reps) != 433 or reps["program_id"].nunique() != 433:
        raise RuntimeError(f"Frozen input invariant failed: expected 433 unique programs, observed {len(reps)} rows")
    if not reps["program_id"].map(loo_status).eq("ROBUST").all():
        raise RuntimeError("LOO table does not confirm ROBUST status for every frozen representative")
    reps["direction"] = reps["NES"].map(lambda x: "UP" if x > 0 else "DOWN")
    reps["leading_edge_set"] = reps["leading_edge_genes"].map(parse_genes)
    return reps.sort_values("program_id").reset_index(drop=True)


def build_pairwise(reps: pd.DataFrame) -> tuple[pd.DataFrame, dict[tuple[str, str], nx.Graph]]:
    rows: list[dict] = []
    graphs: dict[tuple[str, str], nx.Graph] = {}
    for cell_type in CELL_ORDER:
        for direction in DIRECTION_ORDER:
            group = reps[(reps.cell_type == cell_type) & (reps.direction == direction)].sort_values("program_id")
            graph = nx.Graph()
            for row in group.itertuples():
                graph.add_node(row.program_id)
            recs = list(group.itertuples())
            for i in range(len(recs)):
                a = recs[i]
                for j in range(i + 1, len(recs)):
                    b = recs[j]
                    intersection = sorted(a.leading_edge_set & b.leading_edge_set)
                    union_n = len(a.leading_edge_set | b.leading_edge_set)
                    jaccard = len(intersection) / union_n if union_n else 0.0
                    is_edge = jaccard >= EDGE_JACCARD and len(intersection) >= EDGE_MIN_OVERLAP
                    rows.append({
                        "cell_type": cell_type,
                        "direction": direction,
                        "program_id_a": a.program_id,
                        "program_id_b": b.program_id,
                        "collection_a": a.collection,
                        "collection_b": b.collection,
                        "pathway_a": a.gs_name,
                        "pathway_b": b.gs_name,
                        "n_leading_edge_a": len(a.leading_edge_set),
                        "n_leading_edge_b": len(b.leading_edge_set),
                        "n_overlap_genes": len(intersection),
                        "n_union_genes": union_n,
                        "jaccard_similarity": jaccard,
                        "overlap_genes": ";".join(intersection),
                        "graph_edge": is_edge,
                    })
                    if is_edge:
                        graph.add_edge(a.program_id, b.program_id, weight=jaccard,
                                       n_overlap_genes=len(intersection))
            graphs[(cell_type, direction)] = graph
    return pd.DataFrame(rows), graphs


def graph_communities(graph: nx.Graph) -> list[tuple[str, ...]]:
    communities: list[tuple[str, ...]] = []
    components = sorted(nx.connected_components(graph), key=lambda x: min(x))
    for component in components:
        nodes = sorted(component)
        if len(nodes) <= 2:
            communities.append(tuple(nodes))
            continue
        subgraph = graph.subgraph(nodes).copy()
        found = nx.algorithms.community.greedy_modularity_communities(
            subgraph, weight="weight", resolution=1.0
        )
        communities.extend(tuple(sorted(x)) for x in found)
    return sorted(communities, key=lambda x: (-len(x), x[0]))


def assign_modules(reps: pd.DataFrame, graphs: dict[tuple[str, str], nx.Graph]) -> tuple[pd.DataFrame, pd.DataFrame]:
    by_id = reps.set_index("program_id", drop=False)
    module_rows: list[dict] = []
    mapping_rows: list[dict] = []
    for cell_type in CELL_ORDER:
        for direction in DIRECTION_ORDER:
            graph = graphs[(cell_type, direction)]
            communities = graph_communities(graph)
            for idx, members_tuple in enumerate(communities, start=1):
                members = list(members_tuple)
                member_df = by_id.loc[members].copy().reset_index(drop=True)
                module_id = f"HFPM_{CELL_CODE[cell_type]}_{direction}_{idx:03d}"
                gene_counts: Counter[str] = Counter()
                for genes in member_df.leading_edge_set:
                    gene_counts.update(genes)
                extended = sorted(gene_counts)
                if len(members) == 1:
                    core = extended
                else:
                    required = max(CORE_MIN_COUNT_MULTI, math.ceil(CORE_FREQUENCY * len(members)))
                    core = sorted(g for g, count in gene_counts.items() if count >= required)

                weighted_degree = {node: 0.0 for node in members}
                induced = graph.subgraph(members)
                for a, b, data in induced.edges(data=True):
                    weighted_degree[a] += float(data["weight"])
                    weighted_degree[b] += float(data["weight"])
                candidates = member_df.copy()
                candidates["collection_priority"] = candidates.collection.map({"Hallmark": 0, "Reactome": 1}).fillna(2)
                candidates["weighted_degree"] = candidates.program_id.map(weighted_degree)
                candidates["abs_nes"] = candidates.NES.abs()
                candidates = candidates.sort_values(
                    ["collection_priority", "weighted_degree", "padj", "abs_nes", "gs_name"],
                    ascending=[True, False, True, False, True],
                )
                representative = candidates.iloc[0]
                connected = len(members) == 1 or nx.is_connected(induced)
                if len(members) >= 2 and len(core) >= 15 and induced.number_of_edges() >= 1 and connected:
                    status = "PROJECTION_READY"
                elif (
                    len(members) == 1
                    and len(core) >= 15
                    and float(representative.coverage_fraction) >= 0.50
                    and representative.stability_classification == "ROBUST"
                ):
                    status = "SINGLETON_VALID"
                else:
                    status = "ARCHITECTURALLY_AMBIGUOUS"

                min_nes, max_nes = member_df.NES.min(), member_df.NES.max()
                effect_items = [
                    f"{r.program_id}|{r.gs_name}|NES={r.NES:.6g}|FDR={r.padj:.6g}"
                    for r in member_df.sort_values("program_id").itertuples()
                ]
                module_rows.append({
                    "module_id": module_id,
                    "machine_name": module_id,
                    "cell_type": cell_type,
                    "direction": direction,
                    "human_readable_label": clean_label(representative.gs_name),
                    "n_member_pathways": len(members),
                    "representative_program_id": representative.program_id,
                    "representative_pathway": representative.gs_name,
                    "representative_collection": representative.collection,
                    "naming_basis": (
                        f"{representative.collection.upper()}_PRIORITY;MAX_WEIGHTED_DEGREE;"
                        f"FDR_EFFECT_NAME_TIEBREAK;{representative.gs_name}"
                    ),
                    "source_collections": ";".join(sorted(member_df.collection.unique())),
                    "member_program_ids": ";".join(sorted(members)),
                    "member_pathways": ";".join(member_df.sort_values("program_id").gs_name),
                    "member_pathway_effects": ";;".join(effect_items),
                    "core_gene_frequency_threshold": CORE_FREQUENCY if len(members) > 1 else 1.0,
                    "n_core_genes": len(core),
                    "core_genes": ";".join(core),
                    "n_extended_genes": len(extended),
                    "extended_genes": ";".join(extended),
                    "full_NES_range": f"{min_nes:.6g};{max_nes:.6g}",
                    "median_NES": member_df.NES.median(),
                    "min_FDR": member_df.padj.min(),
                    "minimum_measured_coverage": member_df.coverage_fraction.min(),
                    "robustness_summary": (
                        f"{len(members)}/{len(members)} ROBUST;"
                        f"min_direction_consistency={member_df.direction_consistency.min():.6g};"
                        f"min_median_abs_LOO_NES={member_df.median_abs_loo_NES.min():.6g}"
                    ),
                    "graph_nodes": len(members),
                    "graph_edges": induced.number_of_edges(),
                    "graph_connected": connected,
                    "module_status": status,
                })
                for rank, row in enumerate(member_df.sort_values("program_id").itertuples(), start=1):
                    mapping_rows.append({
                        "program_id": row.program_id,
                        "cell_type": cell_type,
                        "direction": direction,
                        "collection": row.collection,
                        "pathway": row.gs_name,
                        "NES": row.NES,
                        "FDR": row.padj,
                        "module_id": module_id,
                        "member_rank_lexicographic": rank,
                        "is_representative_pathway": row.program_id == representative.program_id,
                        "frozen_program_preserved": True,
                    })
    return pd.DataFrame(module_rows), pd.DataFrame(mapping_rows)


def gene_membership(modules: pd.DataFrame, reps: pd.DataFrame) -> pd.DataFrame:
    by_id = reps.set_index("program_id")
    rows = []
    for module in modules.itertuples():
        members = module.member_program_ids.split(";")
        counts: Counter[str] = Counter()
        sources: defaultdict[str, list[str]] = defaultdict(list)
        for program_id in members:
            for gene in by_id.loc[program_id, "leading_edge_set"]:
                counts[gene] += 1
                sources[gene].append(program_id)
        core = set(parse_genes(module.core_genes))
        for gene in sorted(counts):
            rows.append({
                "module_id": module.module_id,
                "cell_type": module.cell_type,
                "direction": module.direction,
                "gene": gene,
                "membership_type": "CORE" if gene in core else "EXTENDED_ONLY",
                "member_pathway_count": counts[gene],
                "n_member_pathways": len(members),
                "member_pathway_frequency": counts[gene] / len(members),
                "source_program_ids": ";".join(sorted(sources[gene])),
            })
    return pd.DataFrame(rows)


def cross_cell_overlap(modules: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, str]]:
    records = list(modules.itertuples())
    rows = []
    shared = set()
    for i, a in enumerate(records):
        genes_a = parse_genes(a.core_genes)
        for b in records[i + 1:]:
            if a.cell_type == b.cell_type:
                continue
            genes_b = parse_genes(b.core_genes)
            intersection = sorted(genes_a & genes_b)
            union_n = len(genes_a | genes_b)
            jaccard = len(intersection) / union_n if union_n else 0.0
            meets = jaccard >= EDGE_JACCARD and len(intersection) >= EDGE_MIN_OVERLAP
            if meets:
                shared.update([a.module_id, b.module_id])
            rows.append({
                "module_id_a": a.module_id,
                "cell_type_a": a.cell_type,
                "direction_a": a.direction,
                "module_id_b": b.module_id,
                "cell_type_b": b.cell_type,
                "direction_b": b.direction,
                "direction_agreement": a.direction == b.direction,
                "n_core_a": len(genes_a),
                "n_core_b": len(genes_b),
                "n_overlap_core_genes": len(intersection),
                "n_union_core_genes": union_n,
                "core_gene_jaccard": jaccard,
                "shared_core_genes": ";".join(intersection),
                "shared_architecture_threshold_pass": meets,
            })
    scopes = {
        module_id: ("CROSS_CELL_SHARED_ARCHITECTURE" if module_id in shared else "CELL_TYPE_SPECIFIC")
        for module_id in modules.module_id
    }
    return pd.DataFrame(rows), scopes


def mapping_hash(mapping: pd.DataFrame) -> str:
    payload = "\n".join(
        f"{row.program_id}\t{row.module_id}"
        for row in mapping.sort_values("program_id").itertuples()
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    reps = load_frozen_representatives()
    pairwise, graphs = build_pairwise(reps)
    modules, mapping = assign_modules(reps, graphs)
    modules_rerun, mapping_rerun = assign_modules(reps, graphs)
    reproducible = mapping_hash(mapping) == mapping_hash(mapping_rerun)
    if not reproducible:
        raise RuntimeError("Deterministic rerun produced a different program-to-module mapping")

    genes = gene_membership(modules, reps)
    cross, scopes = cross_cell_overlap(modules)
    modules["cell_type_architecture"] = modules.module_id.map(scopes)

    pairwise.to_csv(OUT_META / "HFpEF_pathway_similarity_v1.tsv", sep="\t", index=False)
    modules.to_csv(OUT_META / "HFpEF_projection_modules_v1.tsv", sep="\t", index=False)
    genes.to_csv(OUT_META / "HFpEF_module_gene_membership_v1.tsv", sep="\t", index=False)
    mapping.to_csv(OUT / "HFpEF_program_to_module_mapping_v1.tsv", sep="\t", index=False)
    pairwise[pairwise.graph_edge].to_csv(OUT / "HFpEF_pathway_graph_edges_v1.tsv", sep="\t", index=False)
    cross.to_csv(OUT / "HFpEF_cross_cell_module_core_overlap_v1.tsv", sep="\t", index=False)

    mapping.to_csv(SOURCE / "pathway_to_module_alluvial_source.tsv", sep="\t", index=False)
    modules.to_csv(SOURCE / "module_architecture_source.tsv", sep="\t", index=False)
    cross[cross.shared_architecture_threshold_pass].to_csv(
        SOURCE / "cross_cell_module_network_edges.tsv", sep="\t", index=False
    )

    counts = modules.module_status.value_counts().to_dict()
    singleton_modules = int((modules.n_member_pathways == 1).sum())
    singleton_pathways = singleton_modules
    assignments_valid = (
        len(mapping) == 433
        and mapping.program_id.nunique() == 433
        and mapping.groupby("program_id").size().eq(1).all()
        and not modules.groupby("module_id").cell_type.nunique().gt(1).any()
        and not modules.groupby("module_id").direction.nunique().gt(1).any()
    )
    verdict = (
        "PROGRAM_ARCHITECTURE_PASS"
        if assignments_valid and reproducible and singleton_pathways <= 433 / 2
        else "PROGRAM_ARCHITECTURE_TOO_FRAGMENTED"
    )
    summary = {
        "verdict": verdict,
        "frozen_input_programs": 433,
        "modules": int(len(modules)),
        "multi_member_modules": int((modules.n_member_pathways >= 2).sum()),
        "singleton_modules": singleton_modules,
        "singleton_pathway_fraction": singleton_pathways / 433,
        "module_status_counts": counts,
        "cell_type_architecture_counts": modules.cell_type_architecture.value_counts().to_dict(),
        "complete_within_stratum_pairs": int(len(pairwise)),
        "graph_edges": int(pairwise.graph_edge.sum()),
        "cross_cell_pairs": int(len(cross)),
        "cross_cell_shared_pairs": int(cross.shared_architecture_threshold_pass.sum()),
        "mapping_sha256": mapping_hash(mapping),
        "frozen_catalog_sha256": file_sha256(CATALOG_PATH),
        "frozen_loo_sha256": file_sha256(LOO_PATH),
        "deterministic_rerun_identical": reproducible,
        "assignments_valid": bool(assignments_valid),
        "edge_rule": f"Jaccard >= {EDGE_JACCARD} and overlap genes >= {EDGE_MIN_OVERLAP}",
        "core_gene_rule": "singleton=full leading edge; multi-member frequency >=50% and count >=2",
        "phase2_started": False,
        "forbidden_inputs_read": False,
    }
    with open(OUT / "phase15_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
