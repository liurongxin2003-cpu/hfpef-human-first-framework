from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results" / "phase5" / "figure_source"
OUT = ROOT / "figures" / "phase5_drafts"
OUT.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 7.2, "axes.titlesize": 8.2,
    "axes.labelsize": 7.2, "xtick.labelsize": 6.4, "ytick.labelsize": 6.4,
    "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
})

GROUP_ORDER = ["CONTROL", "HFPEF_VEHICLE", "HFPEF_EMPAGLIFLOZIN", "HFPEF_TYA018"]
ANIMAL_ORDER = ["V2501", "V2507", "V2521", "V2523", "V2561", "V2562", "V2547", "V2548"]
GROUP_SHORT = {"CONTROL":"Ctrl", "HFPEF_VEHICLE":"HFpEF", "HFPEF_EMPAGLIFLOZIN":"Empa", "HFPEF_TYA018":"TYA"}
GROUP_COLOR = {"CONTROL":"#4C78A8", "HFPEF_VEHICLE":"#D1495B", "HFPEF_EMPAGLIFLOZIN":"#2A9D8F", "HFPEF_TYA018":"#7B61A8"}
CELL_COLOR = {
    "Cardiomyocyte":"#CC6677", "Fibroblast":"#DDCC77", "Endothelial":"#44AA99",
    "Pericyte":"#88CCEE", "Myeloid_immune":"#AA4499", "Lymphoid_immune":"#332288",
    "Other_ambiguous":"#B8B8B8", "Putative_doublet":"#666666",
}


def panel_label(ax, letter):
    ax.text(-0.08, 1.05, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top")


def clean(ax):
    ax.spines[["top", "right"]].set_visible(False)


def main():
    atlas = pd.read_csv(SRC / "Figure6A_C_atlas.tsv.gz", sep="\t")
    comp = pd.read_csv(SRC / "Figure6B_composition.tsv", sep="\t")
    scores = pd.read_csv(SRC / "Figure6D_animal_celltype_scores.tsv", sep="\t")
    conc = pd.read_csv(SRC / "Figure6E_bulk_snRNA_concordance.tsv", sep="\t")
    loc = pd.read_csv(ROOT / "metadata" / "HFpEF_snRNA_module_localization_v1.tsv", sep="\t")

    retained = atlas[atlas.formal_retained].copy()
    cells = [c for c in ["Cardiomyocyte","Fibroblast","Endothelial","Pericyte","Myeloid_immune","Lymphoid_immune"] if c in retained.cell_type.unique()]
    rng = np.random.default_rng(20260825)
    display_idx = []
    for ct, sub in retained.groupby("cell_type"):
        display_idx.extend(rng.choice(sub.index.to_numpy(), min(len(sub), 2500), replace=False))
    disp = retained.loc[display_idx]

    fig = plt.figure(figsize=(13.3, 9.2), constrained_layout=False)
    outer = gridspec.GridSpec(2, 3, figure=fig, width_ratios=[1.18, 1.0, 1.08], height_ratios=[1.0, 1.02], wspace=0.42, hspace=0.38)

    # A: design strip + atlas.
    gsa = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 0], height_ratios=[0.25, 1], hspace=0.12)
    axd = fig.add_subplot(gsa[0]); axa = fig.add_subplot(gsa[1])
    for i, group in enumerate(GROUP_ORDER):
        axd.add_patch(plt.Rectangle((i, 0.12), 0.88, 0.48, color=GROUP_COLOR[group], ec="none"))
        axd.text(i+0.44, 0.36, f"{GROUP_SHORT[group]}\nn=2", color="white", ha="center", va="center", fontsize=6.5, fontweight="bold")
    axd.annotate("", xy=(0.98,0.36), xytext=(0.88,0.36), arrowprops=dict(arrowstyle="->", lw=0.7, color="#555555"))
    axd.annotate("", xy=(2.02,0.36), xytext=(1.88,0.40), arrowprops=dict(arrowstyle="->", lw=0.7, color="#555555"))
    axd.annotate("", xy=(3.02,0.36), xytext=(1.84,0.16), arrowprops=dict(arrowstyle="->", lw=0.7, color="#555555", connectionstyle="arc3,rad=0.25"))
    axd.set(xlim=(-0.05,3.95), ylim=(0,0.76)); axd.axis("off")
    axd.text(0,0.73,"8 matched animals • left ventricle • biological unit = animal", fontsize=6.7, va="top")
    for ct in sorted(disp.cell_type.unique()):
        s = disp[disp.cell_type == ct]
        axa.scatter(s.umap_1, s.umap_2, s=1.0, alpha=0.72, color=CELL_COLOR.get(ct,"#999999"), rasterized=True, label=ct.replace("_"," "))
    axa.set_title("Broad-cell snRNA atlas", loc="left", pad=3)
    axa.set_xlabel("UMAP 1"); axa.set_ylabel("UMAP 2"); clean(axa)
    axa.legend(frameon=False, markerscale=4.2, fontsize=5.7, ncol=2, loc="upper right", handletextpad=0.2, columnspacing=0.7)
    panel_label(axd, "A")

    # B: animal contribution / composition.
    axb = fig.add_subplot(outer[0, 1])
    mat = comp[comp.cell_type.isin(cells)].pivot_table(index="cell_type", columns="animal_id", values="n_nuclei", fill_value=0).reindex(index=cells, columns=ANIMAL_ORDER)
    frac = mat.div(mat.sum(axis=0), axis=1) * 100
    im = axb.imshow(frac, aspect="auto", cmap=LinearSegmentedColormap.from_list("comp", ["#F7F7F7","#91BFDB","#2166AC"]), vmin=0, vmax=max(35, np.nanpercentile(frac,98)))
    axb.set_xticks(range(8), ANIMAL_ORDER, rotation=55, ha="right")
    axb.set_yticks(range(len(cells)), [c.replace("_"," ") for c in cells])
    for j, animal in enumerate(ANIMAL_ORDER):
        group = comp.loc[comp.animal_id == animal, "group"].iloc[0]
        axb.add_patch(plt.Rectangle((j-0.5,-0.72),1,0.18,color=GROUP_COLOR[group],clip_on=False,ec="none"))
    axb.set_title("Animal contribution and cell-type composition", loc="left", pad=5)
    cb = fig.colorbar(im, ax=axb, fraction=0.035, pad=0.03); cb.set_label("% of retained nuclei / animal")
    panel_label(axb, "B")

    # C: display-only per nucleus fixed-module map.
    axc = fig.add_subplot(outer[0, 2])
    lim = np.nanpercentile(np.abs(disp.module_score_display_human_oriented), 97)
    sc = axc.scatter(disp.umap_1, disp.umap_2, c=disp.module_score_display_human_oriented, s=1.15, alpha=0.75,
                     cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), rasterized=True)
    axc.set_title("Frozen mitochondrial program state", loc="left", pad=3)
    axc.set_xlabel("UMAP 1"); axc.set_ylabel("UMAP 2"); clean(axc)
    cb = fig.colorbar(sc, ax=axc, fraction=0.035, pad=0.03); cb.set_label("human-oriented score\n(display only)")
    axc.text(0.02,0.02,"Per-nucleus visualization; inference is animal × cell type", transform=axc.transAxes, fontsize=5.8, bbox=dict(fc="white",ec="none",alpha=.8,pad=1.5))
    panel_label(axc, "C")

    # D: animal-level state architecture and frozen contrast states.
    axd2 = fig.add_subplot(outer[1, :2])
    sm = scores[scores.cell_type.isin(cells)].pivot(index="cell_type", columns="animal_id", values="snRNA_module_score_human_oriented").reindex(index=cells, columns=ANIMAL_ORDER)
    limd = max(0.5, np.nanmax(np.abs(sm.to_numpy())))
    imd = axd2.imshow(sm, aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-limd,vcenter=0,vmax=limd))
    axd2.set_xticks(range(8), ANIMAL_ORDER, rotation=0)
    axd2.set_yticks(range(len(cells)), [c.replace("_"," ") for c in cells])
    for j, animal in enumerate(ANIMAL_ORDER):
        group = scores.loc[scores.animal_id == animal,"group"].iloc[0]
        axd2.add_patch(plt.Rectangle((j-0.5,-0.72),1,0.18,color=GROUP_COLOR[group],clip_on=False,ec="none"))
    state_cols = [("disease_state","HFpEF"),("empagliflozin_state","Empa"),("TYA018_state","TYA")]
    state_color = {"MATCH":"#2A9D8F","WEAK":"#D9D9D9","OPPOSITE":"#D1495B"}
    x0 = 8.55
    for k,(col,label) in enumerate(state_cols):
        for i,ct in enumerate(cells):
            state = loc.loc[loc.cell_type == ct,col].iloc[0]
            axd2.add_patch(plt.Rectangle((x0+k*0.65-0.23,i-0.23),0.46,0.46,color=state_color[state],ec="white",lw=.4,clip_on=False))
        axd2.text(x0+k*0.65,-0.72,label,ha="center",va="bottom",fontsize=6,rotation=45)
    axd2.set_xlim(-0.5,10.25)
    axd2.set_title("Animal × cell-type pseudobulk state and frozen direction calls", loc="left", pad=16)
    cb = fig.colorbar(imd, ax=axd2, fraction=0.024, pad=0.02); cb.set_label("human-oriented pseudobulk score")
    panel_label(axd2, "D")

    # E: matched bulk ↔ cell-type concordance architecture.
    axe = fig.add_subplot(outer[1, 2])
    summ = conc[(conc.record_type == "SUMMARY") & conc.cell_type.isin(cells)].set_index("cell_type").reindex(cells)
    rho = summ.spearman_rho.to_numpy()
    axe.axvline(0, color="#777777", lw=.7)
    for i,(ct,r) in enumerate(zip(cells,rho)):
        axe.plot([0,r],[i,i],color="#A0A0A0",lw=1.2)
        axe.scatter(r,i,s=32,color="#D1495B" if r<0 else "#2A9D8F",edgecolor="white",lw=.5,zorder=3)
        axe.text(r+(.035 if r>=0 else -.035),i,f"{r:.2f}",ha="left" if r>=0 else "right",va="center",fontsize=6)
    axe.set_yticks(range(len(cells)),[c.replace("_"," ") for c in cells])
    axe.set_ylim(len(cells)-.5,-.5); axe.set_xlim(-1.02,1.02)
    axe.set_xlabel("Spearman ρ across 8 matched animals")
    axe.set_title("Bulk → cell-type localization concordance", loc="left", pad=5)
    clean(axe); panel_label(axe,"E")
    axe.text(.02,.02,"Descriptive pairing only\nNo causal or independent-validation claim",transform=axe.transAxes,fontsize=5.8,va="bottom")

    fig.suptitle("Figure 6 | Cellular localization of mouse therapeutic remodeling", x=0.055, y=0.985, ha="left", fontsize=12, fontweight="bold")
    fig.text(0.055,0.953,"HFPM_CM_DOWN_014 • n = 2 animals/group • MATCHED_ORTHOGONAL",ha="left",fontsize=8.4,color="#333333")
    fig.text(0.985,0.018,"No nucleus-level inferential test; all formal summaries use animal × cell type pseudobulk",ha="right",fontsize=6.2,color="#555555")

    stem = OUT / "HFpEF_Figure6_cellular_localization_v1"
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, bbox_inches="tight", pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)

    # Standalone legend text and machine-readable figure checks.
    legend = """Figure 6 | Cellular localization of mouse therapeutic remodeling. (A) Matched-animal design and broad-cell UMAP atlas after source-paper QC and doublet-aware review. (B) Cell-type composition by animal; the colored top strip denotes the four two-animal groups. (C) Per-nucleus visualization of the frozen human-oriented HFPM_CM_DOWN_014 score; this panel is display-only. (D) Animal × cell-type pseudobulk module scores with pre-frozen disease, empagliflozin and TYA-018 direction states (green, match; grey, weak; red, opposite). (E) Descriptive Spearman concordance between the frozen GSE245034 bulk score and each cell-type snRNA pseudobulk score across the same eight animals. GSE249412 is MATCHED_ORTHOGONAL, not independent validation. n = 2 animals/group; no nucleus-level inferential test was performed.\n"""
    (OUT / "HFpEF_Figure6_legend_v1.txt").write_text(legend, encoding="utf-8")
    with Image.open(stem.with_suffix(".png")) as im:
        qa = pd.DataFrame([{"file":"HFpEF_Figure6_cellular_localization_v1.png","width_px":im.width,"height_px":im.height,"render_open_pass":True,"panels":"A;B;C;D;E","n_animals_per_group_label":True,"matched_orthogonal_label":True,"nucleus_level_inference_prohibited_label":True}])
    qa.to_csv(OUT / "HFpEF_Figure6_QA_v1.tsv",sep="\t",index=False)


if __name__ == "__main__":
    main()
