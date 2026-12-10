#!/usr/bin/env python3
"""Create publication-oriented Phase 1 Figure 1–2 drafts using Python only."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

import matplotlib.colors as mcolors
import matplotlib.patches as patches
import networkx as nx
import numpy as np
import pandas as pd


ROOT = Path(".")
RESULTS = ROOT / "results" / "phase1"
SOURCE = RESULTS / "figure_source"
OUT = ROOT / "figures" / "phase1_drafts"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE.mkdir(parents=True, exist_ok=True)

CELL_TYPES = ["Cardiomyocyte", "Endothelial1", "Fibroblast", "Macrophage", "Pericyte"]
CT_COLORS = {
    "Cardiomyocyte": "#4D6FA9",
    "Endothelial1": "#47A6A0",
    "Fibroblast": "#B48A5A",
    "Macrophage": "#8A6BB2",
    "Pericyte": "#D07C7C",
}
DISEASE_COLORS = {"control": "#4D5D73", "hfpef": "#B84A4A"}
SEX_MARKERS = {"female": "o", "male": "^"}

ATLAS_COLORS = {
    "Cardiomyocyte": "#3B6FB6", "Fibroblast": "#D28B45", "Endothelial1": "#3E9E8F",
    "Pericyte": "#B95866", "Macrophage": "#8064A2", "Endocardial": "#58A6D6",
    "Lymphocyte": "#7CBE55", "Endothelial2": "#76B7B2", "VSMC": "#A5663F",
    "Lymphatic_endothelial": "#8FD0C4", "Neuronal": "#D6B656", "Adipocyte": "#C8A2C8",
    "Proliferating_macrophage": "#A88AC1", "Mast_cell": "#DD6E9F",
}


def style():
    plt.rcParams.update({
        "font.size": 6.2,
        "axes.titlesize": 7.2,
        "axes.labelsize": 6.4,
        "xtick.labelsize": 5.4,
        "ytick.labelsize": 5.4,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.7,
        "legend.frameon": False,
        "legend.fontsize": 5.2,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def panel_label(ax, label, x=-0.08, y=1.03):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def clean_heatmap(ax):
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)


def export_figure(fig, name):
    base = OUT / name
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, bbox_inches="tight",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(base.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def shorten(name):
    for prefix in ("HALLMARK_", "REACTOME_"):
        if name.startswith(prefix):
            name = name[len(prefix):]
    return name.replace("_", " ").title()


def read_inputs():
    coverage = pd.read_csv(ROOT / "metadata" / "SCP3342_donor_celltype_coverage_v1.tsv",
                           sep="\t", dtype={"donor_id": str})
    catalog = pd.read_csv(ROOT / "metadata" / "HFpEF_human_program_catalog_v1.tsv", sep="\t")
    catalog["full_gate_pass"] = catalog["full_gate_pass"].fillna(False).astype(bool)
    loo = pd.read_csv(ROOT / "metadata" / "HFpEF_LOO_stability_v1.tsv", sep="\t",
                      dtype={"omitted_donor": str})
    pca = pd.read_csv(SOURCE / "pseudobulk_PCA_source.tsv", sep="\t", dtype={"donor_id": str})
    scores = pd.read_csv(SOURCE / "donor_program_activity.tsv", sep="\t", dtype={"donor_id": str})
    umap = pd.read_csv(SOURCE / "SCP3342_umap_source.tsv.gz", sep="\t", dtype={"donor_id": str})
    manifest = pd.read_csv(ROOT / "metadata" / "HFpEF_pseudobulk_sample_manifest_v1.tsv",
                           sep="\t", dtype={"donor_id": str})
    return coverage, catalog, loo, pca, scores, umap, manifest


def make_figure1(coverage, catalog, scores, umap, manifest):
    representatives = catalog[catalog["phase2_status"] == "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE"].copy()
    representatives["program_key"] = representatives["collection"] + ":" + representatives["gs_name"]
    program_matrix = representatives.pivot_table(index="program_key", columns="cell_type", values="NES", aggfunc="first")
    order_info = representatives.groupby("program_key").agg(
        collection=("collection", "first"), mean_nes=("NES", "mean"), min_fdr=("padj", "min")
    )
    order_info["collection_order"] = order_info["collection"].map({"Hallmark": 0, "Reactome": 1})
    order_info = order_info.sort_values(["collection_order", "mean_nes", "min_fdr"])
    program_matrix = program_matrix.reindex(order_info.index).reindex(columns=CELL_TYPES)
    program_matrix.reset_index().to_csv(SOURCE / "Figure1D_program_architecture.tsv", sep="\t", index=False)

    donor_score = scores.groupby(["cell_type", "donor_id"], as_index=False)["program_activity"].median()
    donor_meta = manifest.drop_duplicates("donor_id").set_index("donor_id")
    donor_order = donor_meta.sort_values(["original_disease", "biosample_id", "sex"]).index.astype(str).tolist()
    donor_score_matrix = donor_score.pivot(index="cell_type", columns="donor_id", values="program_activity")
    donor_score_matrix = donor_score_matrix.reindex(index=CELL_TYPES, columns=donor_order)
    donor_score_matrix.reset_index().to_csv(SOURCE / "Figure1E_donor_program_consistency.tsv", sep="\t", index=False)

    cov_matrix = coverage.pivot(index="original_cell_type", columns="donor_id", values="nuclei_number")
    cov_matrix = cov_matrix.reindex(columns=donor_order)
    cell_order = coverage.groupby("original_cell_type")["nuclei_number"].sum().sort_values(ascending=False).index
    cov_matrix = cov_matrix.reindex(index=cell_order)
    cov_matrix.reset_index().to_csv(SOURCE / "Figure1C_coverage_matrix.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(7.2, 8.7))
    gs = fig.add_gridspec(4, 4, height_ratios=[1.05, 1.55, 1.55, 1.65],
                          width_ratios=[1.0, 1.0, 1.05, 1.05], hspace=0.62, wspace=0.55)

    # a: fixed workflow
    axa = fig.add_subplot(gs[0, :2]); axa.set_axis_off(); panel_label(axa, "a", -0.03, 1.02)
    axa.set_title("Frozen human-first evidence chain", loc="left", pad=3)
    boxes = [
        (0.02, 0.32, 0.25, 0.42, "SCP3342\n43 donors\n5 eligible cell types", "#D9E5F2"),
        (0.37, 0.32, 0.25, 0.42, "Donor × cell type\nlimma–voom\nsex + pool", "#E6E6E6"),
        (0.72, 0.32, 0.25, 0.42, "Frozen human\nprograms\nLOO-gated", "#F2D7D7"),
    ]
    for x, y, w, h, text, color in boxes:
        axa.add_patch(patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012",
                                             facecolor=color, edgecolor="#555555", linewidth=0.7))
        axa.text(x+w/2, y+h/2, text, ha="center", va="center", fontsize=6.2)
    for x in (0.28, 0.63):
        axa.annotate("", xy=(x+0.075, 0.53), xytext=(x, 0.53),
                     arrowprops=dict(arrowstyle="-|>", lw=0.8, color="#666666"))
    axa.text(0.50, 0.12, "Phase 2 mouse/treatment projection: not run", ha="center",
             color="#777777", fontsize=5.5)

    # b: disease-faceted author UMAP
    bsg = gs[0:2, 2:].subgridspec(1, 2, wspace=0.04)
    baxes = [fig.add_subplot(bsg[0, i]) for i in range(2)]
    for j, disease in enumerate(["control", "hfpef"]):
        ax = baxes[j]
        sub = umap[umap["original_disease"] == disease]
        for ct, group in sub.groupby("original_cell_type", sort=False):
            ax.scatter(group["umap1"], group["umap2"], s=0.22, alpha=0.55,
                       color=ATLAS_COLORS.get(ct, "#999999"), linewidths=0, rasterized=True)
        ax.set_title(f"{disease.upper()}  n={sub.donor_id.nunique()} donors", fontsize=6.5)
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values(): spine.set_visible(False)
        ax.set_aspect("equal", adjustable="datalim")
    panel_label(baxes[0], "b", -0.12, 1.03)
    baxes[0].text(0.0, 1.12, "Author UMAP atlas (all 48,866 nuclei)", transform=baxes[0].transAxes,
                  fontsize=7.2, fontweight="normal")
    handles = [plt.Line2D([0], [0], marker="o", linestyle="", ms=3,
                          color=ATLAS_COLORS[k], label=k.replace("_", " ")) for k in ATLAS_COLORS]
    baxes[1].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.02),
                    ncol=1, handletextpad=0.25, labelspacing=0.18, fontsize=4.2)

    # c: complete technical coverage
    axc = fig.add_subplot(gs[2, :]); panel_label(axc, "c", -0.025, 1.03)
    imc = axc.imshow(np.log10(cov_matrix.to_numpy()+1), aspect="auto", cmap="Blues", rasterized=True)
    axc.set_title("Complete donor × original-cell-type coverage (descriptive)", loc="left", pad=3)
    axc.set_yticks(range(len(cov_matrix))); axc.set_yticklabels([x.replace("_", " ") for x in cov_matrix.index])
    axc.set_xticks(range(len(donor_order))); axc.set_xticklabels(donor_order, rotation=90, fontsize=4.1)
    axc.set_xlabel("Donor (ordered by disease, pool and sex)")
    clean_heatmap(axc)
    cb = fig.colorbar(imc, ax=axc, fraction=0.015, pad=0.012); cb.set_label("log10(nuclei + 1)")
    n_control = sum(donor_meta.loc[donor_order, "original_disease"] == "control")
    axc.axvline(n_control-0.5, color="#B84A4A", lw=0.8)

    # d: all nonredundant robust program architecture
    axd = fig.add_subplot(gs[3, :3]); panel_label(axd, "d", -0.035, 1.03)
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#F1F1F1")
    vmax = max(1.5, np.nanquantile(np.abs(program_matrix.to_numpy()), 0.99))
    imd = axd.imshow(program_matrix.to_numpy(), aspect="auto", cmap=cmap,
                     norm=mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax), rasterized=True)
    axd.set_title(f"Frozen nonredundant human-program architecture (n={len(representatives)})", loc="left", pad=3)
    axd.set_xticks(range(len(CELL_TYPES))); axd.set_xticklabels(CELL_TYPES, rotation=25, ha="right")
    axd.set_yticks([]); axd.set_ylabel("All robust representatives\n(Hallmark + Reactome)")
    clean_heatmap(axd)
    axd.text(0.99, 0.98, "NES: blue −  |  red +", transform=axd.transAxes,
             ha="right", va="top", fontsize=4.5,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.72, pad=1.2))
    hallmark_n = int((order_info["collection"] == "Hallmark").sum())
    if 0 < hallmark_n < len(order_info): axd.axhline(hallmark_n-0.5, color="black", lw=0.5)

    # e: donor consistency using all robust representatives
    axe = fig.add_subplot(gs[3, 3]); panel_label(axe, "e", -0.14, 1.03)
    vals = donor_score_matrix.to_numpy()
    v = max(0.5, np.nanquantile(np.abs(vals), 0.98))
    ime = axe.imshow(vals, aspect="auto", cmap="RdBu_r",
                     norm=mcolors.TwoSlopeNorm(vmin=-v, vcenter=0, vmax=v), rasterized=True)
    axe.set_title("Donor consistency", loc="left", pad=3)
    axe.set_yticks(range(len(CELL_TYPES))); axe.set_yticklabels(CELL_TYPES, fontsize=5.0)
    axe.set_xticks([]); axe.set_xlabel("43 donors")
    clean_heatmap(axe)
    cbe = fig.colorbar(ime, ax=axe, fraction=0.06, pad=0.04); cbe.set_label("Median HFpEF-oriented\nprogram activity")
    axe.axvline(n_control-0.5, color="#B84A4A", lw=0.8)

    fig.suptitle("Figure 1 | Human donor-level atlas and disease-program architecture",
                 x=0.01, y=0.995, ha="left", fontsize=9, fontweight="bold")
    export_figure(fig, "HFpEF_Figure1_phase1_draft")


def build_overlap_network(representatives):
    nodes = representatives[["program_id", "cell_type", "collection", "gs_name", "NES", "padj",
                             "leading_edge_genes"]].copy()
    gene_sets = {
        row.program_id: set(str(row.leading_edge_genes).split(";")) - {"", "nan"}
        for row in nodes.itertuples()
    }
    edges = []
    ids = nodes["program_id"].tolist()
    for i in range(len(ids)-1):
        a = gene_sets[ids[i]]
        for j in range(i+1, len(ids)):
            b = gene_sets[ids[j]]
            union = len(a | b)
            if union == 0:
                continue
            jac = len(a & b) / union
            if jac >= 0.20:
                edges.append((ids[i], ids[j], jac, len(a & b)))
    edge_frame = pd.DataFrame(edges, columns=["program_id_1", "program_id_2", "jaccard", "shared_genes"])
    nodes.to_csv(SOURCE / "Figure2E_program_nodes.tsv", sep="\t", index=False)
    edge_frame.to_csv(SOURCE / "Figure2E_program_overlap_edges.tsv", sep="\t", index=False)
    graph = nx.Graph()
    graph.add_nodes_from(ids)
    graph.add_weighted_edges_from([(a, b, w) for a, b, w, _ in edges])
    return nodes, edge_frame, graph


def make_figure2(catalog, loo, pca):
    representatives = catalog[catalog["phase2_status"] == "ELIGIBLE_PENDING_ORTHOLOG_COVERAGE"].copy()
    candidates = catalog[catalog["full_gate_pass"]].copy()
    nodes, edge_frame, graph = build_overlap_network(representatives)

    # Complete LOO matrix, sorted only by frozen human full-data information.
    row_order = candidates.sort_values(["cell_type", "padj", "abs_NES", "gs_name"])[
        ["cell_type", "collection", "gs_name"]
    ]
    loo_key = loo.copy()
    loo_key["program_key"] = loo_key["cell_type"] + "|" + loo_key["collection"] + "|" + loo_key["gs_name"]
    loo_matrix = loo_key.pivot(index="program_key", columns="omitted_donor", values="loo_NES")
    desired = (row_order["cell_type"] + "|" + row_order["collection"] + "|" + row_order["gs_name"]).tolist()
    donors = sorted(loo_key["omitted_donor"].astype(str).unique(), key=lambda x: int(x))
    loo_matrix.columns = loo_matrix.columns.astype(str)
    loo_matrix = loo_matrix.reindex(index=desired, columns=donors)
    loo_matrix.reset_index().to_csv(SOURCE / "Figure2C_LOO_NES_matrix.tsv.gz", sep="\t", index=False,
                                    compression="gzip")
    candidates.to_csv(SOURCE / "Figure2BD_program_stability.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(7.2, 8.25))
    outer = fig.add_gridspec(3, 5, height_ratios=[1.25, 1.45, 2.15], hspace=0.68, wspace=0.62)

    # a: five fixed cell-type PCA panels
    pca_axes = [fig.add_subplot(outer[0, i]) for i in range(5)]
    for i, ct in enumerate(CELL_TYPES):
        ax = pca_axes[i]; sub = pca[pca["cell_type"] == ct]
        for sex, marker in SEX_MARKERS.items():
            ss = sub[sub["sex"] == sex]
            ax.scatter(ss["PC1"], ss["PC2"], s=15, marker=marker,
                       c=ss["original_disease"].map(DISEASE_COLORS), edgecolor="white", linewidth=0.35, alpha=0.9)
        ax.axhline(0, color="#DDDDDD", lw=0.45); ax.axvline(0, color="#DDDDDD", lw=0.45)
        ax.set_title(f"{ct}\nn={len(sub)}", fontsize=6.3)
        ax.set_xlabel(f"PC1 ({sub.pc1_variance.iloc[0]:.1f}%)")
        if i == 0: ax.set_ylabel(f"PC2 ({sub.pc2_variance.iloc[0]:.1f}%)")
        else: ax.set_yticklabels([])
    panel_label(pca_axes[0], "a", -0.28, 1.08)
    pca_axes[0].text(0, 1.28, "Donor-level pseudobulk structure", transform=pca_axes[0].transAxes,
                     fontsize=7.2)
    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", color=DISEASE_COLORS["control"], label="Control"),
        plt.Line2D([0], [0], marker="o", linestyle="", color=DISEASE_COLORS["hfpef"], label="HFpEF"),
        plt.Line2D([0], [0], marker="o", linestyle="", color="#777777", label="Female"),
        plt.Line2D([0], [0], marker="^", linestyle="", color="#777777", label="Male"),
    ]
    pca_axes[-1].legend(handles=handles, loc="upper left", bbox_to_anchor=(1.03, 1.05), fontsize=4.8)

    # b: effect/FDR architecture for all robust nonredundant programs
    axb = fig.add_subplot(outer[1, :3]); panel_label(axb, "b", -0.08, 1.03)
    for ct in CELL_TYPES:
        sub = representatives[representatives["cell_type"] == ct]
        axb.scatter(sub["NES"], -np.log10(sub["padj"].clip(lower=1e-300)), s=10,
                    c=CT_COLORS[ct], alpha=0.65, linewidth=0, label=ct, rasterized=True)
    axb.axvline(-1.5, color="#777777", ls="--", lw=0.7); axb.axvline(1.5, color="#777777", ls="--", lw=0.7)
    axb.set_xlabel("Full-data NES (HFpEF vs control)"); axb.set_ylabel("−log10 FDR")
    axb.set_title(f"Nonredundant robust program effects (n={len(representatives)})", loc="left", pad=3)
    axb.legend(ncol=3, loc="upper right", fontsize=4.8)

    # d: immutable stability gates
    axd = fig.add_subplot(outer[1, 3:]); panel_label(axd, "d", -0.16, 1.03)
    class_colors = {"ROBUST": "#3A7D44", "DONOR_DEPENDENT": "#B84A4A",
                    "DIRECTION_STABLE_BUT_WEAK": "#C69C39", "NOT_SUPPORTED": "#AAAAAA"}
    for cls, sub in candidates.groupby("stability_classification"):
        axd.scatter(sub["abs_NES"], sub["direction_consistency"],
                    s=np.clip(sub["median_abs_loo_NES"].fillna(1)*6, 6, 22),
                    c=class_colors.get(cls, "#999999"), alpha=0.65, linewidth=0,
                    label=cls.replace("_", " ").title(), rasterized=True)
    axd.axvline(1.5, color="#777777", ls="--", lw=0.7)
    axd.axhline(39/43, color="#777777", ls="--", lw=0.7)
    axd.set_ylim(0.75, 1.012); axd.set_xlabel("|Full-data NES|"); axd.set_ylabel("LOO direction consistency")
    axd.set_title("Frozen effect and stability gates", loc="left", pad=3)
    axd.legend(loc="lower right", fontsize=4.6)

    # c: complete 975 × 43 LOO NES matrix
    axc = fig.add_subplot(outer[2, :3]); panel_label(axc, "c", -0.08, 1.03)
    values = loo_matrix.to_numpy()
    vmax = max(1.5, np.nanquantile(np.abs(values), 0.995))
    imc = axc.imshow(values, aspect="auto", cmap="RdBu_r",
                     norm=mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax), rasterized=True)
    axc.set_title(f"Complete LOO NES matrix ({len(loo_matrix)} candidates × 43 omissions)", loc="left", pad=3)
    axc.set_xlabel("Omitted donor"); axc.set_ylabel("Programs ordered by cell type and human FDR")
    axc.set_xticks(range(len(donors))); axc.set_xticklabels(donors, rotation=90, fontsize=3.7)
    axc.set_yticks([]); clean_heatmap(axc)
    cbc = fig.colorbar(imc, ax=axc, fraction=0.025, pad=0.015); cbc.set_label("LOO NES")
    sizes = row_order.groupby("cell_type", sort=False).size().reindex(CELL_TYPES).fillna(0).astype(int)
    for boundary in np.cumsum(sizes)[:-1]: axc.axhline(boundary-0.5, color="black", lw=0.35)

    # e: all-program leading-edge overlap network
    axe = fig.add_subplot(outer[2, 3:]); panel_label(axe, "e", -0.16, 1.03)
    if len(edge_frame):
        pos = nx.spring_layout(graph, seed=20260825, iterations=60,
                               k=1.8/math.sqrt(max(1, graph.number_of_nodes())), weight="weight")
        edge_widths = [0.15 + 0.8*graph[u][v]["weight"] for u, v in graph.edges()]
        nx.draw_networkx_edges(graph, pos, ax=axe, width=edge_widths, alpha=0.12, edge_color="#777777")
        node_ct = nodes.set_index("program_id")["cell_type"]
        node_colors = [CT_COLORS[node_ct[n]] for n in graph.nodes()]
        nx.draw_networkx_nodes(graph, pos, ax=axe, node_size=7, node_color=node_colors,
                               linewidths=0.15, edgecolors="white", alpha=0.9)
        axe.set_title(f"Leading-edge overlap network\n{len(nodes)} programs; {len(edge_frame)} edges (Jaccard ≥0.20)",
                      loc="left", pad=3)
        h = [plt.Line2D([0],[0],marker="o",linestyle="",ms=3,color=CT_COLORS[ct],label=ct) for ct in CELL_TYPES]
        axe.legend(handles=h, loc="lower left", fontsize=4.5, ncol=1)
    else:
        axe.text(0.5, 0.5, "No overlap edges at Jaccard ≥0.20", ha="center", va="center")
    axe.set_axis_off()

    fig.suptitle("Figure 2 | Donor-level robustness and stability architecture",
                 x=0.01, y=0.995, ha="left", fontsize=9, fontweight="bold")
    export_figure(fig, "HFpEF_Figure2_phase1_draft")


def main():
    style()
    coverage, catalog, loo, pca, scores, umap, manifest = read_inputs()
    make_figure1(coverage, catalog, scores, umap, manifest)
    make_figure2(catalog, loo, pca)
    print({
        "figure1": str(OUT / "HFpEF_Figure1_phase1_draft.svg"),
        "figure2": str(OUT / "HFpEF_Figure2_phase1_draft.svg"),
        "backend": "Python",
    })


if __name__ == "__main__":
    main()
