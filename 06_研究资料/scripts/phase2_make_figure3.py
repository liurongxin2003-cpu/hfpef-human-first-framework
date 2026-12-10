#!/usr/bin/env python3
"""Render publication-oriented Phase 2 Figure 3 using Python only."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image


plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.size'] = 6.0
plt.rcParams['axes.spines.top'] = False
plt.rcParams['axes.spines.right'] = False
plt.rcParams['legend.frameon'] = False

ROOT = Path(".")
RESULTS = ROOT / "results" / "phase2"
SOURCE = RESULTS / "figure_source"
OUT = ROOT / "figures" / "phase2_drafts"
SOURCE.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

DATASETS = ["GSE245034", "GSE249409", "GSE236584"]
MODEL_LABELS = {
    "GSE245034": "HFD/L-NAME\nTENAYA  n=8+8",
    "GSE249409": "HFD+mTAC\nTENAYA  n=5+5",
    "GSE236584": "HFD/L-NAME\nindependent  n=6+6",
}
MODEL_COLORS = {"GSE245034": "#4C78A8", "GSE249409": "#C89C5C", "GSE236584": "#8064A2"}
CELL_COLORS = {
    "Cardiomyocyte": "#4C78A8", "Endothelial1": "#3BA7A0", "Fibroblast": "#C49A6C",
    "Macrophage": "#8064A2", "Pericyte": "#CF6F6F",
}
CLASS_COLORS = {
    "HIGH_FIDELITY": "#2F7D4A", "PARTIAL_FIDELITY": "#8FBF9B",
    "DISCORDANT": "#C96B6B", "NOT_EVALUABLE": "#D2D2D2",
}
CLASS_CODES = {"HIGH_FIDELITY": "H", "PARTIAL_FIDELITY": "P", "DISCORDANT": "D", "NOT_EVALUABLE": "NE"}
CONSENSUS_ORDER = ["PAN_MODEL_CONSERVED", "MODEL_CLASS_CONSERVED", "MODEL_SPECIFIC", "CROSS_MODEL_DISCORDANT", "NOT_EVALUABLE"]


def panel_label(ax, label: str, x=-0.08, y=1.02) -> None:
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


def short_label(text: str, n: int = 31) -> str:
    return text if len(text) <= n else text[:n - 1] + "…"


def main() -> None:
    fidelity = pd.read_csv(ROOT / "metadata" / "HFpEF_translational_fidelity_v1.tsv", sep="\t")
    fidelity = fidelity[fidelity.module_projection_tier.eq("PRIMARY")].copy()
    consensus = pd.read_csv(ROOT / "metadata" / "HFpEF_cross_model_consensus_v1.tsv", sep="\t")
    coverage = pd.read_csv(ROOT / "metadata" / "HFpEF_module_ortholog_coverage_v1.tsv", sep="\t")
    coverage = coverage[coverage.module_projection_tier.eq("PRIMARY")].copy()
    consensus["consensus_rank"] = consensus.cross_model_consensus.map({x: i for i, x in enumerate(CONSENSUS_ORDER)})
    consensus["cell_rank"] = consensus.cell_type.map({x: i for i, x in enumerate(CELL_COLORS)})
    consensus = consensus.sort_values(["consensus_rank", "cell_rank", "module_id"])
    module_order = consensus.module_id.tolist()
    module_info = consensus.set_index("module_id")

    coverage.to_csv(SOURCE / "Figure3A_primary_ortholog_platform_coverage.tsv", sep="\t", index=False)
    fidelity.to_csv(SOURCE / "Figure3B_primary_fidelity_matrix.tsv", sep="\t", index=False)
    consensus.drop(columns=["consensus_rank", "cell_rank"]).to_csv(
        SOURCE / "Figure3D_primary_consensus_alluvial.tsv", sep="\t", index=False
    )

    component_cols = ["component_direction", "component_sign", "component_rank",
                      "component_cosine", "component_enrichment", "component_sample_score"]
    evaluable = fidelity[fidelity.fidelity_classification.ne("NOT_EVALUABLE")]
    fingerprints = evaluable.groupby("dataset")[component_cols].mean().reindex(DATASETS)
    fingerprints["n_evaluable_modules"] = evaluable.groupby("dataset").size().reindex(DATASETS)
    fingerprints.reset_index().to_csv(SOURCE / "Figure3C_model_fidelity_fingerprint.tsv", sep="\t", index=False)

    support = fidelity.assign(support=fidelity.fidelity_classification.isin(["HIGH_FIDELITY", "PARTIAL_FIDELITY"]))
    support_matrix = support.pivot(index="module_id", columns="dataset", values="support").reindex(index=module_order, columns=DATASETS)
    patterns = support_matrix.apply(lambda row: "".join("1" if bool(x) else "0" for x in row), axis=1)
    pattern_table = patterns.value_counts().rename_axis("support_pattern_GSE245034_GSE249409_GSE236584").reset_index(name="n_primary_modules")
    pattern_table = pattern_table.sort_values(["n_primary_modules", "support_pattern_GSE245034_GSE249409_GSE236584"], ascending=[False, False])
    pattern_table.to_csv(SOURCE / "Figure3E_primary_support_intersections.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(7.2, 9.0))
    gs = fig.add_gridspec(3, 4, height_ratios=[0.85, 1.35, 1.05], width_ratios=[1, 1, 1, 1.08],
                          hspace=0.44, wspace=0.48)

    # a: frozen translation architecture and complete coverage strip.
    axa = fig.add_subplot(gs[0, :3]); panel_label(axa, "a", -0.04, 1.02)
    axa.set_title("Frozen human-module → ortholog → mouse-model translation architecture", loc="left", pad=4)
    axa.set_axis_off()
    boxes = [
        (0.01, 0.58, 0.20, 0.25, "26 PRIMARY\nhuman modules\n5 cell origins", "#D9E5F2"),
        (0.29, 0.58, 0.22, 0.25, "Ensembl 115\none-to-one core gate\n22 pass all models", "#E7E7E7"),
    ]
    for x, y, w, h, text, color in boxes:
        axa.add_patch(patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012",
                                             facecolor=color, edgecolor="#666666", lw=0.7))
        axa.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=5.7)
    axa.annotate("", xy=(0.285, 0.705), xytext=(0.215, 0.705),
                 arrowprops=dict(arrowstyle="-|>", color="#666666", lw=0.8))
    x_positions = [0.59, 0.74, 0.89]
    for x, dataset in zip(x_positions, DATASETS):
        n_support = int(fidelity[(fidelity.dataset == dataset) & fidelity.fidelity_classification.isin(["HIGH_FIDELITY", "PARTIAL_FIDELITY"])].shape[0])
        axa.add_patch(patches.FancyBboxPatch((x, 0.56), 0.12, 0.29, boxstyle="round,pad=0.01",
                                             facecolor=mcolors.to_rgba(MODEL_COLORS[dataset], 0.16),
                                             edgecolor=MODEL_COLORS[dataset], lw=0.8))
        axa.text(x + 0.06, 0.705, f"{dataset}\n{n_support}/26 support", ha="center", va="center", fontsize=5.2)
        axa.annotate("", xy=(x, 0.705), xytext=(0.515, 0.705),
                     arrowprops=dict(arrowstyle="-|>", color="#888888", lw=0.55))
    cov_pivot = coverage.pivot(index="module_id", columns="dataset", values="coverage_status").reindex(module_order)[DATASETS]
    cov_color = {"ORTHOLOG_PASS": "#4F8A63", "ORTHOLOG_WEAK": "#D9B66F", "ORTHOLOG_FAIL": "#C96B6B"}
    left, bottom, width, height = 0.01, 0.10, 0.98, 0.27
    cell_w, cell_h = width / 26, height / 3
    for j, module_id in enumerate(module_order):
        for i, dataset in enumerate(DATASETS):
            status = cov_pivot.loc[module_id, dataset]
            axa.add_patch(patches.Rectangle((left + j*cell_w, bottom + (2-i)*cell_h), cell_w*0.93, cell_h*0.84,
                                            facecolor=cov_color[status], edgecolor="white", lw=0.15))
    axa.text(0.01, 0.39, "Complete 26 × 3 core-coverage gate", fontsize=5.2, color="#555555")
    for i, dataset in enumerate(DATASETS):
        axa.text(0.995, bottom + (2-i+0.42)*cell_h, dataset, ha="right", va="center", fontsize=4.4)
    axa.set_xlim(0, 1.08); axa.set_ylim(0, 1)

    # c: multidimensional model fingerprint radar.
    axc = fig.add_subplot(gs[0, 3], projection="polar"); panel_label(axc, "c", -0.20, 1.08)
    labels = ["Direction", "Gene sign", "Rank", "Cosine", "Enrichment", "Sample score"]
    angles = np.linspace(0, 2*np.pi, len(labels), endpoint=False).tolist(); angles += angles[:1]
    for dataset in DATASETS:
        values = fingerprints.loc[dataset, component_cols].to_numpy(float).tolist(); values += values[:1]
        axc.plot(angles, values, color=MODEL_COLORS[dataset], lw=1.1, label=f"{dataset} (n={int(fingerprints.loc[dataset, 'n_evaluable_modules'])})")
        axc.fill(angles, values, color=MODEL_COLORS[dataset], alpha=0.08)
    axc.set_xticks(angles[:-1]); axc.set_xticklabels(labels, fontsize=4.2)
    axc.set_ylim(0, 1); axc.set_yticks([0.5, 1.0]); axc.set_yticklabels(["0.5", "1"], fontsize=4)
    axc.set_title("Model fidelity fingerprints", fontsize=6.2, pad=10)
    axc.legend(loc="lower center", bbox_to_anchor=(0.5, -0.40), fontsize=4.1)

    # b: hero complete matrix.
    axb = fig.add_subplot(gs[1:, :3]); panel_label(axb, "b", -0.04, 1.02)
    axb.set_title("Complete PRIMARY module × mouse-model fidelity architecture", loc="left", pad=4)
    axb.set_xlim(-0.28, 3); axb.set_ylim(len(module_order), 0)
    for i, module_id in enumerate(module_order):
        info = module_info.loc[module_id]
        axb.add_patch(patches.Rectangle((-0.27, i + 0.08), 0.05, 0.84,
                                        color=CELL_COLORS[info.cell_type], lw=0))
        for j, dataset in enumerate(DATASETS):
            row = fidelity[(fidelity.module_id == module_id) & (fidelity.dataset == dataset)].iloc[0]
            color = CLASS_COLORS[row.fidelity_classification]
            axb.add_patch(patches.Rectangle((j + 0.03, i + 0.06), 0.94, 0.88,
                                            facecolor=color, edgecolor="white", lw=0.45))
            score = "—" if pd.isna(row.fidelity_score) else f"{row.fidelity_score:.2f}"
            code = CLASS_CODES[row.fidelity_classification]
            text_color = "white" if row.fidelity_classification in {"HIGH_FIDELITY", "DISCORDANT"} else "#222222"
            axb.text(j + 0.50, i + 0.51, f"{code}  {score}", ha="center", va="center", fontsize=4.35, color=text_color)
    labels_y = [f"{mid}  {short_label(module_info.loc[mid].human_readable_label)}" for mid in module_order]
    axb.set_yticks(np.arange(len(module_order)) + 0.5); axb.set_yticklabels(labels_y, fontsize=3.8)
    axb.set_xticks(np.arange(3) + 0.5); axb.set_xticklabels([MODEL_LABELS[x] for x in DATASETS], fontsize=5.2)
    axb.xaxis.tick_top(); axb.tick_params(length=0)
    for spine in axb.spines.values(): spine.set_visible(False)
    handles = [patches.Patch(color=CLASS_COLORS[x], label=f"{CLASS_CODES[x]}  {x.replace('_',' ').title()}") for x in CLASS_COLORS]
    axb.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.055), ncol=4, fontsize=4.4)
    axb.text(-0.27, -0.9, "human cell-type origin", fontsize=4.4, color="#555555")

    # d: every primary module flows to one consensus state.
    axd = fig.add_subplot(gs[1, 3]); panel_label(axd, "d", -0.18, 1.02)
    axd.set_title("Primary modules → consensus states", loc="left", pad=4)
    axd.set_axis_off()
    left_order = consensus.sort_values(["cell_rank", "module_id"])
    left_y = {mid: i for i, mid in enumerate(left_order.module_id)}
    state_counts = consensus.cross_model_consensus.value_counts()
    present_states = [x for x in CONSENSUS_ORDER if state_counts.get(x, 0) > 0]
    slots = []
    for state in present_states:
        slots.extend([state] * int(state_counts[state]))
    right_y = {}
    cursor = 0
    for state in present_states:
        mids = sorted(consensus[consensus.cross_model_consensus == state].module_id)
        for mid in mids:
            right_y[mid] = cursor; cursor += 1
    for mid in left_order.module_id:
        cell = module_info.loc[mid].cell_type
        axd.plot([0.05, 0.72], [left_y[mid], right_y[mid]], color=CELL_COLORS[cell], alpha=0.55, lw=0.7)
    start = 0
    for state in present_states:
        n = int(state_counts[state])
        center = start + (n - 1) / 2
        axd.text(0.76, center, f"{state.replace('_',' ')}\nn={n}", va="center", fontsize=4.5)
        start += n
    axd.text(0.05, -1.2, "26 modules", fontsize=4.5)
    axd.set_xlim(0, 1.25); axd.set_ylim(26, -2)

    # e: support intersection UpSet-like map.
    axe = fig.add_subplot(gs[2, 3]); panel_label(axe, "e", -0.18, 1.02)
    axe.set_title("Cross-model support intersections", loc="left", pad=4)
    patterns_order = pattern_table.support_pattern_GSE245034_GSE249409_GSE236584.tolist()
    counts = pattern_table.n_primary_modules.to_numpy()
    x = np.arange(len(patterns_order)) + 1.35
    axe.bar(x, counts, color="#6F7F8F", width=0.65)
    for xi, count in zip(x, counts): axe.text(xi, count + 0.15, str(count), ha="center", fontsize=4.5)
    max_count = max(counts) if len(counts) else 1
    dot_base = -max(2.4, max_count * 0.40)
    spacing = max(0.6, max_count * 0.10)
    for xi, pattern in zip(x, patterns_order):
        ys = [dot_base - i*spacing for i in range(3)]
        active = []
        for i, bit in enumerate(pattern):
            color = MODEL_COLORS[DATASETS[i]] if bit == "1" else "#D7D7D7"
            axe.scatter(xi, ys[i], s=12, color=color, zorder=3)
            if bit == "1": active.append(ys[i])
        if len(active) > 1: axe.plot([xi, xi], [min(active), max(active)], color="#555555", lw=0.6, zorder=2)
    for i, dataset in enumerate(DATASETS):
        axe.text(0.92, dot_base - i*spacing, dataset, ha="right", va="center", fontsize=4.2)
    axe.set_xticks([]); axe.set_ylabel("Primary modules")
    axe.set_ylim(dot_base - 2.7*spacing, max_count + 1.2)
    axe.set_xlim(0.72, x.max() + 0.55)
    axe.spines["bottom"].set_visible(False)

    fig.suptitle("Figure 3 | Cross-model translational fidelity of frozen human modules",
                 x=0.01, y=0.995, ha="left", fontsize=9, fontweight="bold")
    export(fig, "HFpEF_Figure3_phase2_draft")
    print({"primary_modules": len(module_order), "models": 3, "backend": "Python", "panels": 5})


if __name__ == "__main__":
    main()
