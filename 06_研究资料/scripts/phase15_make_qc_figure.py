#!/usr/bin/env python3
"""Render human-only Phase 1.5 module architecture QC using Python only."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(".")
RESULTS = ROOT / "results" / "phase15"
SOURCE = RESULTS / "figure_source"
OUT = ROOT / "figures" / "phase15_qc"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE.mkdir(parents=True, exist_ok=True)

CELL_ORDER = ["Cardiomyocyte", "Endothelial1", "Fibroblast", "Macrophage", "Pericyte"]
CELL_COLORS = {
    "Cardiomyocyte": "#4C78A8",
    "Endothelial1": "#3BA7A0",
    "Fibroblast": "#C49A6C",
    "Macrophage": "#8064A2",
    "Pericyte": "#CF6F6F",
}
STATUS_COLORS = {
    "PROJECTION_READY": "#3F8A56",
    "SINGLETON_VALID": "#5E81AC",
    "ARCHITECTURALLY_AMBIGUOUS": "#B8B8B8",
}


def style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
    })


def panel_label(ax, label: str, x=-0.08, y=1.03) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def export(fig, stem: str) -> None:
    base = OUT / stem
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    tmp = OUT / f"{stem}.tmp.png"
    fig.savefig(tmp, dpi=600, bbox_inches="tight", facecolor="white")
    with Image.open(tmp) as image:
        image.convert("RGB").save(base.with_suffix(".tiff"), compression="tiff_lzw", dpi=(600, 600))
    tmp.unlink()
    plt.close(fig)


def main() -> None:
    style()
    modules = pd.read_csv(ROOT / "metadata" / "HFpEF_projection_modules_v1.tsv", sep="\t")
    mapping = pd.read_csv(RESULTS / "HFpEF_program_to_module_mapping_v1.tsv", sep="\t")
    cross = pd.read_csv(RESULTS / "HFpEF_cross_cell_module_core_overlap_v1.tsv", sep="\t")

    cell_rank = {cell: i for i, cell in enumerate(CELL_ORDER)}
    modules["cell_rank"] = modules.cell_type.map(cell_rank)
    modules["direction_rank"] = modules.direction.map({"DOWN": 0, "UP": 1})
    modules = modules.sort_values(["cell_rank", "direction_rank", "n_member_pathways", "module_id"],
                                  ascending=[True, True, False, True]).reset_index(drop=True)
    module_order = modules.module_id.tolist()
    module_pos = {module_id: i for i, module_id in enumerate(module_order)}

    legend = modules[[
        "module_id", "machine_name", "cell_type", "direction", "human_readable_label",
        "module_status", "cell_type_architecture", "representative_pathway",
        "n_member_pathways", "n_core_genes", "n_extended_genes", "median_NES", "min_FDR",
    ]].copy()
    legend.to_csv(SOURCE / "HFpEF_human_only_module_legend_v1.tsv", sep="\t", index=False)

    # Panel C source: complete cell-type × module signed architecture.
    arch = pd.DataFrame(np.nan, index=CELL_ORDER, columns=module_order)
    for row in modules.itertuples():
        arch.loc[row.cell_type, row.module_id] = row.median_NES
    arch.reset_index(names="cell_type").to_csv(SOURCE / "celltype_module_architecture_matrix.tsv", sep="\t", index=False)
    modules.drop(columns=["cell_rank", "direction_rank"]).to_csv(
        SOURCE / "module_size_gene_status_audit.tsv", sep="\t", index=False
    )

    fig = plt.figure(figsize=(7.2, 7.4))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.18, 1.0],
                            hspace=0.40, wspace=0.35)

    # a: every pathway flows once into its frozen module.
    axa = fig.add_subplot(grid[0, 0]); panel_label(axa, "a", -0.08, 1.02)
    axa.set_title("Complete pathway → module assignment (433 pathways)", loc="left", pad=4)
    map_order = mapping.copy()
    map_order["cell_rank"] = map_order.cell_type.map(cell_rank)
    map_order["direction_rank"] = map_order.direction.map({"DOWN": 0, "UP": 1})
    map_order = map_order.sort_values(["cell_rank", "direction_rank", "collection", "pathway", "program_id"])
    left_y = {pid: y for y, pid in enumerate(map_order.program_id)}
    right_sorted = mapping.sort_values("module_id").program_id.tolist()
    right_y = {pid: y for y, pid in enumerate(right_sorted)}
    for row in map_order.itertuples():
        y0 = left_y[row.program_id]
        y1 = right_y[row.program_id]
        axa.plot([0, 1], [y0, y1], color=CELL_COLORS[row.cell_type], lw=0.32, alpha=0.34,
                 rasterized=True)
    axa.text(0, len(mapping) + 9, "Frozen pathways", ha="left", va="bottom", fontsize=6.3)
    axa.text(1, len(mapping) + 9, f"{len(modules)} modules", ha="right", va="bottom", fontsize=6.3)
    axa.set_xlim(-0.03, 1.03); axa.set_ylim(-5, len(mapping) + 20); axa.set_xticks([]); axa.set_yticks([])
    for spine in axa.spines.values(): spine.set_visible(False)
    for cell, color in CELL_COLORS.items():
        axa.plot([], [], color=color, lw=1.5, label=cell)
    axa.legend(loc="lower left", ncol=2, fontsize=4.8, handlelength=1.3, columnspacing=0.8)

    # b: cross-cell core-gene similarity network, descriptive only.
    axb = fig.add_subplot(grid[0, 1]); panel_label(axb, "b", -0.11, 1.02)
    passing = cross[cross.shared_architecture_threshold_pass].copy()
    graph = nx.Graph()
    for row in modules.itertuples():
        graph.add_node(row.module_id, cell_type=row.cell_type, direction=row.direction,
                       status=row.module_status, size=row.n_member_pathways)
    for row in passing.itertuples():
        graph.add_edge(row.module_id_a, row.module_id_b, weight=row.core_gene_jaccard)
    connected_nodes = sorted(n for n in graph if graph.degree(n) > 0)
    isolated_nodes = sorted(n for n in graph if graph.degree(n) == 0)
    pos = {}
    if connected_nodes:
        inner = nx.spring_layout(graph.subgraph(connected_nodes), seed=1515, weight="weight",
                                 k=0.36, iterations=300, scale=0.68)
        pos.update(inner)
    for idx, node in enumerate(isolated_nodes):
        angle = 2 * np.pi * idx / max(1, len(isolated_nodes))
        pos[node] = np.array([np.cos(angle), np.sin(angle)])
    nx.draw_networkx_edges(graph, pos, ax=axb, edge_color="#8F8F8F", width=0.70, alpha=0.70)
    for direction, marker in [("DOWN", "o"), ("UP", "^")]:
        nodes = [n for n, d in graph.nodes(data=True) if d["direction"] == direction]
        nx.draw_networkx_nodes(
            graph, pos, nodelist=nodes, ax=axb,
            node_color=[CELL_COLORS[graph.nodes[n]["cell_type"]] for n in nodes],
            node_shape=marker,
            node_size=[8 + 2.0 * np.sqrt(graph.nodes[n]["size"]) for n in nodes],
            linewidths=0.2, edgecolors="white", alpha=0.90,
        )
    axb.set_title(f"Cross-cell core-gene architecture ({len(modules)} modules; {len(passing)} links)", loc="left", pad=4)
    axb.text(0.0, -0.04, "Isolates: outer ring   Circles: DOWN   Triangles: UP   Not interaction",
             transform=axb.transAxes, fontsize=4.8, color="#666666")
    axb.set_axis_off()

    # c: complete module architecture heatmap.
    axc = fig.add_subplot(grid[1, 0]); panel_label(axc, "c", -0.08, 1.02)
    values = arch.to_numpy(dtype=float)
    vmax = max(1.5, np.nanquantile(np.abs(values), 0.98))
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#EEEEEE")
    image = axc.imshow(values, aspect="auto", cmap=cmap,
                       norm=mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax), rasterized=True)
    axc.set_title("Complete cell-type × higher-order-module NES architecture", loc="left", pad=4)
    axc.set_yticks(range(len(CELL_ORDER))); axc.set_yticklabels(CELL_ORDER)
    axc.set_xticks([]); axc.set_xlabel(f"All {len(modules)} modules, ordered by cell type and direction")
    boundaries = []
    cumulative = 0
    for cell in CELL_ORDER[:-1]:
        cumulative += int((modules.cell_type == cell).sum())
        boundaries.append(cumulative - 0.5)
    for boundary in boundaries:
        axc.axvline(boundary, color="white", lw=0.7)
    cbar = fig.colorbar(image, ax=axc, fraction=0.025, pad=0.015); cbar.set_label("Median human NES")

    # d: honest condensation/status audit.
    axd = fig.add_subplot(grid[1, 1]); panel_label(axd, "d", -0.11, 1.02)
    for status, group in modules.groupby("module_status"):
        axd.scatter(group.n_member_pathways, group.n_core_genes,
                    s=12 + 1.5 * np.sqrt(group.n_extended_genes),
                    c=STATUS_COLORS[status], alpha=0.72, linewidths=0, label=f"{status} (n={len(group)})")
    axd.axhline(15, color="#666666", ls="--", lw=0.7)
    axd.axvline(1.5, color="#AAAAAA", ls=":", lw=0.7)
    axd.set_xscale("log", base=2)
    axd.set_xticks([1, 2, 4, 8, 16, 32]); axd.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axd.set_xlabel("Member pathways per module")
    axd.set_ylabel("Core genes")
    axd.set_title("Condensation and projection-status audit", loc="left", pad=4)
    axd.legend(loc="upper right", fontsize=4.6)
    axd.text(0.02, 0.02, "Core threshold = 15 genes\nModule count is not target-tuned",
             transform=axd.transAxes, fontsize=4.7, color="#666666", va="bottom")

    fig.suptitle("Phase 1.5 QC | Human-only higher-order program architecture",
                 x=0.01, y=0.995, ha="left", fontsize=9, fontweight="bold")
    export(fig, "HFpEF_Phase15_module_architecture_QC")
    print({"modules": len(modules), "pathways": len(mapping), "cross_cell_links": len(passing), "backend": "Python"})


if __name__ == "__main__":
    main()
