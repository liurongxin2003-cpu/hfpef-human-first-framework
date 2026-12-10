#!/usr/bin/env python3
"""Python-only Figure 4 rendering for frozen Phase 3 restoration architecture."""

from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures/phase3_drafts"
SOURCEDIR = ROOT / "results/phase3/figure_source"
FIGDIR.mkdir(parents=True, exist_ok=True)
SOURCEDIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 6,
    "axes.titlesize": 7,
    "axes.labelsize": 6,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.7,
    "legend.frameon": False,
})

GROUP_COLORS = {
    "CONTROL": "#7A8793",
    "HFPEF_VEHICLE": "#B95F59",
    "HFPEF_EMPAGLIFLOZIN": "#4C78A8",
    "HFPEF_TYA018": "#C89C5C",
}
GROUPS = ["CONTROL", "HFPEF_VEHICLE", "HFPEF_EMPAGLIFLOZIN", "HFPEF_TYA018"]
DRUG_COLORS = {"EMPAGLIFLOZIN": "#4C78A8", "TYA018": "#C89C5C"}
CLASS_COLORS = {
    "REVERSED": "#3C8D62",
    "PERSISTENT": "#D8B56A",
    "DISCORDANT": "#C96565",
    "MODEL_NOT_CONSERVED": "#B8BDC3",
}
MODULE_COLORS = {
    "HFPM_CM_DOWN_014": "#4C78A8",
    "HFPM_EC1_DOWN_008": "#36A7A2",
    "HFPM_FB_DOWN_001": "#C89C5C",
    "HFPM_FB_DOWN_003": "#9B7653",
}


def panel_label(ax, label, x=-0.08, y=1.03):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def export(fig, stem):
    fig.savefig(FIGDIR / f"{stem}.svg", bbox_inches="tight")
    fig.savefig(FIGDIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIGDIR / f"{stem}.png", dpi=350, bbox_inches="tight")
    fig.savefig(FIGDIR / f"{stem}.tiff", dpi=600, bbox_inches="tight")


def main():
    restoration = pd.read_csv(ROOT / "metadata/HFpEF_treatment_restoration_v1.tsv", sep="\t")
    primary = restoration.loc[restoration.treatment_tier.eq("PRIMARY")].copy()
    display = pd.read_csv(ROOT / "metadata/HFpEF_module_display_labels_v1.tsv", sep="\t")
    display_map = display.set_index("module_id")["display_label"].to_dict()
    classification = pd.read_csv(ROOT / "metadata/HFpEF_treatment_classification_v1.tsv", sep="\t")
    classification = classification.loc[classification.treatment_tier.eq("PRIMARY")].copy()
    trajectory = pd.read_csv(ROOT / "results/phase3/projection/phase3_primary_core_gene_trajectories_v1.tsv.gz", sep="\t")
    sample_manifest = pd.read_csv(ROOT / "metadata/HFpEF_phase3_mouse_sample_manifest_v1.tsv", sep="\t")

    module_order = ["HFPM_CM_DOWN_014", "HFPM_EC1_DOWN_008", "HFPM_FB_DOWN_001", "HFPM_FB_DOWN_003"]
    drug_order = ["EMPAGLIFLOZIN", "TYA018"]

    primary.to_csv(SOURCEDIR / "Figure4B_primary_restoration_matrix.tsv", sep="\t", index=False)
    primary[["module_id", "drug", "disease_score_difference_oriented", "disease_score_ci_low", "disease_score_ci_high",
             "treatment_score_difference_oriented", "treatment_score_ci_low", "treatment_score_ci_high",
             "restoration_index", "treatment_classification"]].to_csv(
        SOURCEDIR / "Figure4C_disease_treatment_vectors.tsv", sep="\t", index=False
    )
    classification[["module_id", "drug", "treatment_classification", "drug_comparison_state"]].to_csv(
        SOURCEDIR / "Figure4D_drug_state_alluvial.tsv", sep="\t", index=False
    )
    trajectory.to_csv(SOURCEDIR / "Figure4E_complete_core_gene_trajectories.tsv", sep="\t", index=False)
    sample_manifest.groupby("phase3_group", sort=False).size().rename("n_animals").reset_index().to_csv(
        SOURCEDIR / "Figure4A_four_group_architecture.tsv", sep="\t", index=False
    )

    fig = plt.figure(figsize=(7.2, 9.2), facecolor="white")
    gs = fig.add_gridspec(3, 4, height_ratios=[1.2, 2.8, 4.5], width_ratios=[1.2, 1.2, 1.1, 1.1], hspace=0.42, wspace=0.55)

    # a: frozen architecture.
    axa = fig.add_subplot(gs[0, :3]); axa.axis("off"); panel_label(axa, "a", -0.02, 1.02)
    axa.set_title("Frozen human program → disease model → treatment architecture", loc="left", pad=2)
    boxes = [
        (0.00, 0.36, 0.20, 0.36, "4 frozen PRIMARY\nhuman modules", "#D8E4F0"),
        (0.27, 0.36, 0.20, 0.36, "GSE245034 disease\nControl 8 → HFpEF 8", "#F1D9D7"),
        (0.54, 0.56, 0.20, 0.29, "Empagliflozin\nn=11", "#D8E5F1"),
        (0.54, 0.16, 0.20, 0.29, "TYA-018\nn=11", "#F3E4C9"),
        (0.81, 0.36, 0.18, 0.36, "Two evidence layers\nscore + ranked genes", "#E7E7E7"),
    ]
    for x, y, w, h, label, color in boxes:
        axa.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.015", facecolor=color, edgecolor="#666", lw=0.7))
        axa.text(x+w/2, y+h/2, label, ha="center", va="center", fontsize=5.5)
    for p1, p2 in [((0.20, 0.54), (0.27, 0.54)), ((0.47, 0.54), (0.54, 0.70)), ((0.47, 0.54), (0.54, 0.30)), ((0.74, 0.70), (0.81, 0.56)), ((0.74, 0.30), (0.81, 0.48))]:
        axa.annotate("", xy=p2, xytext=p1, arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#777"))
    axa.text(0.01, 0.04, "Fixed core genes • Ensembl 115 one-to-one orthologs • no module reselection", fontsize=5, color="#555")
    axa.set_xlim(-0.02, 1.02); axa.set_ylim(0, 1)

    # d: frozen state comparison, intentionally retains the all-persistent result.
    axd = fig.add_subplot(gs[0, 3]); panel_label(axd, "d", -0.18, 1.02)
    axd.set_title("Drug-state transitions", loc="left", pad=2)
    axd.axis("off")
    xcols = [0.00, 0.35, 0.55, 0.78]
    headers = ["Module", "E", "T", "Compare"]
    for x, h in zip(xcols, headers): axd.text(x, 1.02, h, fontsize=4.5, fontweight="bold")
    aliases = {"HFPM_CM_DOWN_014":"CM14", "HFPM_EC1_DOWN_008":"EC08", "HFPM_FB_DOWN_001":"FB01", "HFPM_FB_DOWN_003":"FB03"}
    for i, mid in enumerate(module_order):
        y = 0.82 - i*0.20
        sub = primary[primary.module_id.eq(mid)].set_index("drug")
        comp = classification[classification.module_id.eq(mid)].drug_comparison_state.iloc[0]
        ecls = sub.loc["EMPAGLIFLOZIN", "treatment_classification"]
        tcls = sub.loc["TYA018", "treatment_classification"]
        axd.plot([0.12, 0.35, 0.55, 0.78], [y, y, y, y], color=MODULE_COLORS[mid], lw=1.1, alpha=0.6, zorder=1)
        axd.text(0.00, y, aliases[mid], va="center", fontsize=4.5, color=MODULE_COLORS[mid], fontweight="bold")
        for x, cls in [(0.35, ecls), (0.55, tcls)]:
            code = {"PERSISTENT":"P", "MODEL_NOT_CONSERVED":"MNC", "REVERSED":"R", "DISCORDANT":"D"}[cls]
            axd.add_patch(Rectangle((x-0.065, y-0.055), 0.13, 0.11, facecolor=CLASS_COLORS[cls], edgecolor="white", lw=0.4, zorder=2))
            axd.text(x, y, code, ha="center", va="center", fontsize=3.7, fontweight="bold", zorder=3)
        axd.add_patch(Rectangle((0.76, y-0.055), 0.28, 0.11, facecolor="#E5E5E5", edgecolor="white", lw=0.4, zorder=2))
        axd.text(0.90, y, "PB" if comp == "PERSISTENT_BOTH" else comp.replace("_", " "), ha="center", va="center", fontsize=3.7, zorder=3)
    axd.text(0.00, 0.02, "P persistent  •  MNC model not conserved  •  PB persistent both", fontsize=3.4, color="#555")
    axd.set_xlim(0, 1.25); axd.set_ylim(0, 1.1)

    # b: hero integrated matrix.
    axb = fig.add_subplot(gs[1, :2]); panel_label(axb, "b", -0.10, 1.03)
    axb.set_title("Complete PRIMARY module × drug restoration evidence", loc="left", pad=4)
    axb.set_xlim(-0.62, 2); axb.set_ylim(4, 0)
    for i, mid in enumerate(module_order):
        disease = primary[primary.module_id.eq(mid)].iloc[0]
        axb.add_patch(Rectangle((-0.58, i+0.05), 0.12, 0.90, facecolor=MODULE_COLORS[mid], edgecolor="none"))
        axb.text(-0.52, i+0.5, f"Dg\n{disease.disease_score_hedges_g:.2f}", ha="center", va="center", fontsize=3.2, color="white", fontweight="bold")
        for j, drug in enumerate(drug_order):
            r = primary[(primary.module_id == mid) & (primary.drug == drug)].iloc[0]
            cls = r.treatment_classification
            axb.add_patch(Rectangle((j+0.03, i+0.06), 0.94, 0.88, facecolor=CLASS_COLORS[cls], edgecolor="white", lw=0.8))
            code = {"REVERSED":"R", "PERSISTENT":"P", "DISCORDANT":"D", "MODEL_NOT_CONSERVED":"MNC"}[cls]
            axb.text(j+0.5, i+0.30, f"{code}   RI {r.restoration_index:+.2f}", ha="center", va="center", fontsize=5, fontweight="bold")
            axb.text(j+0.5, i+0.55, f"g {r.treatment_score_hedges_g:+.2f}  NES* {r.treatment_enrichment_oriented_NES:+.2f}", ha="center", va="center", fontsize=4.2)
            axb.text(j+0.5, i+0.76, f"RI CI [{r.restoration_index_ci_low:+.2f}, {r.restoration_index_ci_high:+.2f}]", ha="center", va="center", fontsize=3.7)
    axb.set_xticks([0.5, 1.5], ["Empagliflozin\nn=11", "TYA-018\nn=11"])
    axb.xaxis.tick_top()
    axb.set_yticks(np.arange(4)+0.5, [textwrap.fill(display_map[m], 28) for m in module_order], fontsize=4.4)
    axb.tick_params(length=0)
    for spine in axb.spines.values(): spine.set_visible(False)
    handles = [Rectangle((0,0),1,1,facecolor=c, label=k.replace("_"," ")) for k,c in CLASS_COLORS.items()]
    axb.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=4.2)

    # c: fixed disease/countereffect quadrant.
    axc = fig.add_subplot(gs[1, 2:]); panel_label(axc, "c", -0.10, 1.03)
    axc.set_title("Disease effect vs treatment countereffect", loc="left", pad=4)
    xvals = primary.disease_score_difference_oriented.to_numpy()
    yvals = -primary.treatment_score_difference_oriented.to_numpy()
    lim = max(0.9, np.nanmax(np.abs(np.r_[xvals, yvals])) * 1.25)
    axc.axhline(0, color="#999", lw=0.6); axc.axvline(0, color="#999", lw=0.6)
    axc.plot([-lim, lim], [-lim, lim], ls="--", lw=0.7, color="#777", label="complete restoration y=x")
    axc.fill_between([0, lim], [0, lim], [0, 0], color="#DCECE2", alpha=0.55, zorder=0)
    for mid in module_order:
        for drug in drug_order:
            r = primary[(primary.module_id == mid) & (primary.drug == drug)].iloc[0]
            x = r.disease_score_difference_oriented
            y = -r.treatment_score_difference_oriented
            xerr = np.array([[x-r.disease_score_ci_low], [r.disease_score_ci_high-x]])
            ylo, yhi = -r.treatment_score_ci_high, -r.treatment_score_ci_low
            yerr = np.array([[y-ylo], [yhi-y]])
            axc.errorbar(x, y, xerr=xerr, yerr=yerr, fmt="o", ms=4.5, color=DRUG_COLORS[drug], mec=MODULE_COLORS[mid], mew=1.2, ecolor=DRUG_COLORS[drug], elinewidth=0.6, capsize=1.5)
            short = aliases[mid]
            axc.text(x+0.025, y+0.025, short, fontsize=3.8, color=MODULE_COLORS[mid])
    axc.set_xlim(-0.1, lim); axc.set_ylim(-0.25, lim)
    axc.set_xlabel("Human-oriented disease effect\nHFpEF vehicle − control")
    axc.set_ylabel("Treatment countereffect\n−(drug − vehicle)")
    drug_handles = [plt.Line2D([0],[0], marker='o', color='none', markerfacecolor=c, markeredgecolor=c, label=k.title()) for k,c in DRUG_COLORS.items()]
    axc.legend(handles=drug_handles, loc="upper left", fontsize=4.2)
    axc.text(0.98, 0.03, "green: movement toward control", transform=axc.transAxes, ha="right", fontsize=4, color="#47785A")

    # e: every mapped/modelled core gene, alphabetic within frozen module.
    axe = fig.add_subplot(gs[2, :]); panel_label(axe, "e", -0.025, 1.02)
    axe.set_title("Complete frozen core-gene trajectory architecture (group-mean gene z score)", loc="left", pad=4)
    group_order = GROUPS
    pivot = trajectory.pivot_table(index=["module_id", "mouse_gene_symbol"], columns="group", values="mean_gene_z").reindex(columns=group_order)
    ordered_index = []
    for mid in module_order:
        ordered_index.extend([(mid, g) for g in sorted(pivot.loc[mid].index)])
    pivot = pivot.reindex(pd.MultiIndex.from_tuples(ordered_index, names=pivot.index.names))
    vmax = max(0.8, float(np.nanquantile(np.abs(pivot.to_numpy()), 0.98)))
    im = axe.imshow(pivot.to_numpy(), aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax), interpolation="nearest")
    axe.set_xticks(np.arange(4), ["Control\nn=8", "HFpEF vehicle\nn=8", "Empagliflozin\nn=11", "TYA-018\nn=11"])
    axe.xaxis.tick_top(); axe.tick_params(axis="x", length=0)
    axe.set_yticks(np.arange(len(pivot)), [idx[1] for idx in pivot.index], fontsize=2.35)
    axe.tick_params(axis="y", length=0, pad=1)
    start = 0
    for mid in module_order:
        n = sum(idx[0] == mid for idx in pivot.index)
        axe.add_patch(Rectangle((-0.60, start-0.5), 0.16, n, facecolor=MODULE_COLORS[mid], clip_on=False, edgecolor="none"))
        axe.text(-0.65, start + (n-1)/2, mid.replace("HFPM_", ""), rotation=90, ha="center", va="center", fontsize=3.3, color=MODULE_COLORS[mid], clip_on=False)
        if start > 0: axe.axhline(start-0.5, color="white", lw=1.2)
        start += n
    cbar = fig.colorbar(im, ax=axe, fraction=0.012, pad=0.012)
    cbar.set_label("Mean gene z", fontsize=5); cbar.ax.tick_params(labelsize=4)
    for spine in axe.spines.values(): spine.set_visible(False)

    fig.suptitle("Figure 4 | Therapeutic restoration architecture of frozen human programs", x=0.01, y=0.995, ha="left", fontsize=9, fontweight="bold")
    export(fig, "HFpEF_Figure4_phase3_draft")
    print({"primary_modules": 4, "module_drug_cells": 8, "core_gene_rows": len(pivot), "panels": 5, "backend": "Python"})


if __name__ == "__main__":
    main()
