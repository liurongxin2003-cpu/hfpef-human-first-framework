#!/usr/bin/env python3
"""Python-only Figure 5 for pre-frozen hEHT validation."""

from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd


ROOT=Path(__file__).resolve().parents[1]
FIGDIR=ROOT/"figures/phase4_drafts"; SOURCEDIR=ROOT/"results/phase4/figure_source"
FIGDIR.mkdir(parents=True,exist_ok=True); SOURCEDIR.mkdir(parents=True,exist_ok=True)
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans","sans-serif"],
    "svg.fonttype":"none","pdf.fonttype":42,"font.size":6,"axes.titlesize":7,"axes.labelsize":6,
    "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":.7,"legend.frameon":False})

GROUP_COLORS={"CTRL":"#7A8793","FIBRO":"#B79A78","HFPEF":"#B95F59","HFPEF_SGLT2I":"#4C78A8"}
MODULE_COLORS={"HFPM_CM_DOWN_014":"#4C78A8","HFPM_EC1_DOWN_008":"#36A7A2"}
CLASS_COLORS={"HET_CONCORDANT_COUNTER_REMODELING":"#3C8D62","HET_CONCORDANT_PERSISTENCE":"#D8B56A",
              "HET_DISCORDANT":"#C96565","HET_MODEL_NOT_CONSERVED":"#B8BDC3","HET_NOT_EVALUABLE":"#E3E3E3"}
COMPONENTS=["disease_direction_both","score_counterdirection_both","enrichment_counterdirection_both","positive_RI_both","core_gene_effect_sign_concordance_pass"]
COMP_LABELS=["Disease\ndirection","Score\ncounter","NES\ncounter","RI>0\nboth","Core-gene\nsigns"]

def plabel(ax,s,x=-.08,y=1.03): ax.text(x,y,s,transform=ax.transAxes,fontsize=8,fontweight="bold",va="bottom")
def export(fig,stem):
    fig.savefig(FIGDIR/f"{stem}.svg",bbox_inches="tight"); fig.savefig(FIGDIR/f"{stem}.pdf",bbox_inches="tight")
    fig.savefig(FIGDIR/f"{stem}.png",dpi=350,bbox_inches="tight"); fig.savefig(FIGDIR/f"{stem}.tiff",dpi=600,bbox_inches="tight")

def main():
    manifest=pd.read_csv(ROOT/"metadata/HFpEF_hET_sample_manifest_v1.tsv",sep="\t")
    scores=pd.read_csv(ROOT/"results/phase4/projection/GSE329125_sample_module_scores_v1.tsv",sep="\t")
    val=pd.read_csv(ROOT/"metadata/HFpEF_hET_validation_v1.tsv",sep="\t")
    cross=pd.read_csv(ROOT/"metadata/HFpEF_cross_system_pharmacology_v1.tsv",sep="\t")
    core=pd.read_csv(ROOT/"results/phase4/projection/GSE329125_complete_core_gene_effects_v1.tsv",sep="\t")
    modules=["HFPM_CM_DOWN_014","HFPM_EC1_DOWN_008"]
    labels=val.set_index("module_id").display_label.to_dict()

    manifest.to_csv(SOURCEDIR/"Figure5A_hET_design.tsv",sep="\t",index=False)
    scores[scores.group.isin(["CTRL","HFPEF","HFPEF_SGLT2I"])].to_csv(SOURCEDIR/"Figure5B_sample_module_projection.tsv",sep="\t",index=False)
    cross.to_csv(SOURCEDIR/"Figure5C_mouse_hET_concordance.tsv",sep="\t",index=False)
    core.to_csv(SOURCEDIR/"Figure5D_complete_core_gene_effects.tsv",sep="\t",index=False)
    val.to_csv(SOURCEDIR/"Figure5E_state_vectors.tsv",sep="\t",index=False)
    fibro=val[["module_id","fibro_score_difference_oriented","fibro_enrichment_oriented_NES","fibro_enrichment_fdr"]]
    fibro.to_csv(SOURCEDIR/"Figure5_supplement_Fibro_context.tsv",sep="\t",index=False)

    fig=plt.figure(figsize=(7.2,9.0),facecolor="white")
    gs=fig.add_gridspec(3,4,height_ratios=[1.25,2.25,4.5],width_ratios=[1.2,1.2,1.15,1.05],hspace=.46,wspace=.58)

    # a design and boundary.
    axa=fig.add_subplot(gs[0,:2]); axa.axis("off"); plabel(axa,"a",-.03,1.02)
    axa.set_title("Mixed human engineered-tissue pharmacology design",loc="left",pad=2)
    boxes=[(.00,.48,.19,.30,"Ctrl\nn=3",GROUP_COLORS["CTRL"]),(.25,.48,.19,.30,"Fibro\nn=3 context",GROUP_COLORS["FIBRO"]),
           (.50,.48,.19,.30,"HFpEF-like\nn=3",GROUP_COLORS["HFPEF"]),(.76,.48,.22,.30,"HFpEF + SGLT2i\nn=3",GROUP_COLORS["HFPEF_SGLT2I"])]
    for x,y,w,h,t,c in boxes:
        axa.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=.012",facecolor=c+"33",edgecolor=c,lw=.8)); axa.text(x+w/2,y+h/2,t,ha="center",va="center",fontsize=5)
    axa.annotate("",xy=(.76,.63),xytext=(.69,.63),arrowprops=dict(arrowstyle="-|>",color="#777",lw=.8))
    axa.text(.01,.27,"GPL21185 processed normalized signal • 3 biological hEHT replicates/group",fontsize=4.7,color="#555")
    axa.text(.01,.10,"Mixed hiPS-CM + hiPS-Epi + HUVEC: program projection, not cell localization",fontsize=4.7,color="#555")
    axa.text(.01,-.05,"Source-paper context: relaxation improved with SGLT2i; function was not re-measured here",fontsize=4.3,color="#777")
    axa.set_xlim(-.02,1.02); axa.set_ylim(0,1)

    # c component concordance.
    axc=fig.add_subplot(gs[0,2:]); plabel(axc,"c",-.12,1.02)
    axc.set_title("Mouse–hEHT empagliflozin concordance",loc="left",pad=3)
    mat=cross.set_index("module_id").loc[modules,COMPONENTS].astype(int).to_numpy()
    axc.imshow(mat,aspect="auto",cmap=mpl.colors.ListedColormap(["#D5D8DB","#5A9B72"]),vmin=0,vmax=1)
    axc.set_xticks(range(5),COMP_LABELS,fontsize=3.8); axc.xaxis.tick_top(); axc.tick_params(length=0)
    axc.set_yticks(range(2),["Mito complex I","RNA processing"],fontsize=4.2)
    for i,mid in enumerate(modules):
        for j in range(5): axc.text(j,i,"P" if mat[i,j] else "F",ha="center",va="center",fontsize=4.5,fontweight="bold",color="white" if mat[i,j] else "#666")
        cls=cross.set_index("module_id").loc[mid,"cross_system_classification"].replace("_"," ")
        axc.text(5.05,i,cls,va="center",fontsize=4.0,color="#555")
    axc.set_xlim(-.5,7.2)
    axc.text(-.45,1.75,"P component pass  •  F component fail",fontsize=3.5,color="#666")
    for s in axc.spines.values(): s.set_visible(False)

    # b hero sample projection.
    axb=fig.add_subplot(gs[1,:]); plabel(axb,"b",-.025,1.03)
    axb.set_title("Complete projection of both frozen programs across core pharmacology samples",loc="left",pad=4)
    core_groups=["CTRL","HFPEF","HFPEF_SGLT2I"]
    sample_order=manifest[manifest.group.isin(core_groups)].sort_values(["group","biological_replicate"]).sample_id.tolist()
    pivot=scores.pivot(index="module_id",columns="sample_id",values="human_oriented_module_score").loc[modules,sample_order]
    vmax=max(.8,float(np.abs(pivot.to_numpy()).max()))
    im=axb.imshow(pivot.to_numpy(),aspect="auto",cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax),extent=[0,9,2,0])
    group_lookup=manifest.set_index("sample_id").group
    for j,sid in enumerate(sample_order): axb.add_patch(Rectangle((j, -.20),1,.14,facecolor=GROUP_COLORS[group_lookup[sid]],clip_on=False,edgecolor="white",lw=.3))
    for i,mid in enumerate(modules):
        r=val[val.module_id.eq(mid)].iloc[0]
        axb.add_patch(Rectangle((9.15,i+.06),2.75,.88,facecolor=CLASS_COLORS[r.hET_pharmacology_class],alpha=.75,edgecolor="white"))
        code=r.hET_pharmacology_class.replace("HET_","").replace("CONCORDANT_","").replace("_"," ")
        axb.text(10.525,i+.30,code,ha="center",va="center",fontsize=4.6,fontweight="bold")
        axb.text(10.525,i+.58,f"Disease g {r.disease_score_hedges_g:+.2f}  NES* {r.disease_enrichment_oriented_NES:+.2f}",ha="center",fontsize=4)
        axb.text(10.525,i+.78,f"SGLT2i g {r.treatment_score_hedges_g:+.2f}  NES* {r.treatment_enrichment_oriented_NES:+.2f}",ha="center",fontsize=4)
    axb.set_xlim(0,12); axb.set_ylim(2,0)
    axb.set_xticks(np.arange(9)+.5,[f"{group_lookup[s].replace('HFPEF_SGLT2I','SGLT2i').replace('HFPEF','HFpEF').title()}\nR{manifest.set_index('sample_id').loc[s,'biological_replicate']}" for s in sample_order],fontsize=4)
    axb.xaxis.tick_top(); axb.tick_params(length=0)
    axb.set_yticks([.5,1.5],[textwrap.fill(labels[m],40) for m in modules],fontsize=4.8)
    cbar=fig.colorbar(im,ax=axb,fraction=.012,pad=.01); cbar.set_label("Human-oriented score",fontsize=4.5); cbar.ax.tick_params(labelsize=4)
    for s in axb.spines.values(): s.set_visible(False)

    # d complete core-gene effects.
    axd=fig.add_subplot(gs[2,:3]); plabel(axd,"d",-.04,1.02)
    axd.set_title("Complete frozen core-gene directional map in hEHT",loc="left",pad=3)
    effect_cols=["HFPEF_VS_CTRL_effect","SGLT2I_VS_HFPEF_effect","SGLT2I_VS_CTRL_effect"]
    ordered=[]
    for mid in modules: ordered.extend([(mid,g) for g in sorted(core[core.module_id.eq(mid)].human_gene_symbol)])
    p=core.set_index(["module_id","human_gene_symbol"]).loc[ordered]
    arr=p[effect_cols].to_numpy(); vmax=max(.5,float(np.nanquantile(np.abs(arr),.98)))
    im2=axd.imshow(arr,aspect="auto",cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax),interpolation="nearest")
    axd.set_xticks(range(3),["HFpEF − Ctrl","SGLT2i − HFpEF","SGLT2i − Ctrl"]); axd.xaxis.tick_top(); axd.tick_params(axis="x",length=0)
    axd.set_yticks(range(len(p)),[x[1] for x in p.index],fontsize=2.35); axd.tick_params(axis="y",length=0,pad=1)
    start=0
    for mid in modules:
        n=sum(x[0]==mid for x in p.index)
        axd.add_patch(Rectangle((-.62,start-.5),.16,n,facecolor=MODULE_COLORS[mid],clip_on=False,edgecolor="none"))
        axd.text(-.68,start+(n-1)/2,"CM014" if mid.startswith("HFPM_CM") else "EC008",rotation=90,ha="center",va="center",fontsize=3.5,color=MODULE_COLORS[mid],clip_on=False)
        if start: axd.axhline(start-.5,color="white",lw=1.2)
        start+=n
    cb=fig.colorbar(im2,ax=axd,fraction=.018,pad=.015); cb.set_label("Expression difference",fontsize=4.5); cb.ax.tick_params(labelsize=4)
    for s in axd.spines.values(): s.set_visible(False)

    # e observed state vectors relative to Ctrl.
    axe=fig.add_subplot(gs[2,3]); plabel(axe,"e",-.20,1.02)
    axe.set_title("Observed hEHT state vectors",loc="left",pad=3)
    axe.axvline(0,color="#888",lw=.7)
    ymap={modules[0]:1.25,modules[1]:.35}
    for mid in modules:
        r=val[val.module_id.eq(mid)].iloc[0]; y=ymap[mid]
        xs=[0,r.disease_score_difference_oriented,r.treated_control_residual_score_oriented]
        axe.plot(xs,[y,y,y],color=MODULE_COLORS[mid],lw=1,alpha=.55,zorder=1)
        axe.annotate("",xy=(xs[1],y),xytext=(xs[0],y),arrowprops=dict(arrowstyle="-|>",color=GROUP_COLORS["HFPEF"],lw=1.2))
        axe.annotate("",xy=(xs[2],y),xytext=(xs[1],y),arrowprops=dict(arrowstyle="-|>",color=GROUP_COLORS["HFPEF_SGLT2I"],lw=1.2))
        axe.errorbar(xs[1],y,xerr=[[xs[1]-r.disease_score_ci_low],[r.disease_score_ci_high-xs[1]]],fmt='o',color=GROUP_COLORS["HFPEF"],ms=4,capsize=2)
        axe.errorbar(xs[2],y,xerr=[[xs[2]-r.treated_control_residual_score_ci_low],[r.treated_control_residual_score_ci_high-xs[2]]],fmt='o',color=GROUP_COLORS["HFPEF_SGLT2I"],ms=4,capsize=2)
        axe.scatter(0,y,color=GROUP_COLORS["CTRL"],s=18,zorder=3)
        axe.text(min(xs)-.05,y+.18,"Mito complex I" if mid.startswith("HFPM_CM") else "RNA processing",fontsize=4.2,color=MODULE_COLORS[mid])
        axe.text(min(xs)-.05,y-.20,"MODEL NOT CONSERVED",fontsize=3.8,color="#777")
    axe.set_yticks([]); axe.set_xlabel("Human-oriented score difference vs Ctrl")
    axe.set_ylim(-.05,1.65); axe.text(.02,.02,"Ctrl ●  HFpEF ●  SGLT2i ●",transform=axe.transAxes,fontsize=3.7,color="#555")

    fig.suptitle("Figure 5 | Human engineered-tissue pharmacological validation",x=.01,y=.995,ha="left",fontsize=9,fontweight="bold")
    export(fig,"HFpEF_Figure5_phase4_draft")
    print({"formal_modules":2,"core_gene_rows":len(p),"panels":5,"backend":"Python"})

if __name__=="__main__": main()
