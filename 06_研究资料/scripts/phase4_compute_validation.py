#!/usr/bin/env python3
"""Compute frozen hEHT module validation, cross-system concordance and Phase 5 gate."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/phase4"
(OUT / "projection").mkdir(parents=True, exist_ok=True)
(OUT / "figure_source").mkdir(parents=True, exist_ok=True)
N_BOOT = 5000
GROUPS = ["CTRL", "FIBRO", "HFPEF", "HFPEF_SGLT2I"]
CONTRAST_GROUPS = {
    "HFPEF_VS_CTRL": ("HFPEF", "CTRL"),
    "SGLT2I_VS_HFPEF": ("HFPEF_SGLT2I", "HFPEF"),
    "SGLT2I_VS_CTRL": ("HFPEF_SGLT2I", "CTRL"),
    "FIBRO_VS_CTRL": ("FIBRO", "CTRL"),
}
FORMAL_MODULES = ["HFPM_CM_DOWN_014", "HFPM_EC1_DOWN_008"]


def seed(tag: str) -> int:
    return int(hashlib.sha256(tag.encode()).hexdigest()[:8], 16)


def bh(values: pd.Series) -> pd.Series:
    x = values.to_numpy(float); out = np.full(len(x), np.nan)
    good = np.isfinite(x)
    if not good.any(): return pd.Series(out, index=values.index)
    idx = np.where(good)[0]; order = idx[np.argsort(x[good])]
    q = x[order] * len(order) / np.arange(1, len(order)+1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out[order] = np.minimum(q, 1)
    return pd.Series(out, index=values.index)


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    n1, n0 = len(a), len(b)
    pooled = np.sqrt(((n1-1)*np.var(a, ddof=1) + (n0-1)*np.var(b, ddof=1))/(n1+n0-2))
    if not np.isfinite(pooled) or pooled == 0: return np.nan
    return (1 - 3/(4*(n1+n0)-9)) * (np.mean(a)-np.mean(b))/pooled


def ci(values: list[float]) -> tuple[float, float]:
    x = np.asarray(values, float); x = x[np.isfinite(x)]
    return (float(np.quantile(x, .025)), float(np.quantile(x, .975))) if len(x) else (np.nan, np.nan)


manifest = pd.read_csv(ROOT / "metadata/HFpEF_hET_sample_manifest_v1.tsv", sep="\t")
expr = pd.read_csv(OUT / "expression/GSE329125_selected_gene_expression_v1.tsv.gz", sep="\t")
expr = expr.set_index("human_gene_symbol")
coverage = pd.read_csv(ROOT / "metadata/HFpEF_hET_module_coverage_v1.tsv", sep="\t")
display = pd.read_csv(ROOT / "metadata/HFpEF_module_display_labels_v1.tsv", sep="\t").set_index("module_id")
membership = pd.read_csv(ROOT / "metadata/HFpEF_module_gene_membership_v1.tsv", sep="\t")
phase3 = pd.read_csv(ROOT / "metadata/HFpEF_treatment_restoration_v1.tsv", sep="\t")
phase3_primary = phase3[(phase3.treatment_tier == "PRIMARY") & (phase3.drug == "EMPAGLIFLOZIN")].copy()
phase4_gate = pd.read_csv(ROOT / "metadata/HFpEF_phase4_hET_eligibility_v1.tsv", sep="\t")

manifest["group"] = pd.Categorical(manifest.group, GROUPS, ordered=True)
manifest = manifest.sort_values(["group", "biological_replicate"])
sample_ids = manifest.sample_id.tolist()
groups = manifest.set_index("sample_id").group
expr = expr[sample_ids]

score_vectors, raw_vectors, module_genes = {}, {}, {}
score_rows = []
for row in coverage.itertuples(index=False):
    genes = sorted(str(row.measured_core_gene_symbols).split(";"))
    genes = [g for g in genes if g in expr.index]
    module_genes[row.module_id] = genes
    mat = expr.loc[genes].to_numpy(float)
    raw = mat.mean(axis=0)
    sd = mat.std(axis=1, ddof=1); good = sd > 0
    z = (mat[good] - mat[good].mean(axis=1, keepdims=True))/sd[good, None]
    standardized = z.mean(axis=0)
    direction = membership.loc[membership.module_id.eq(row.module_id), "direction"].iloc[0]
    sign = 1 if direction == "UP" else -1
    oriented = standardized * sign
    raw_vectors[row.module_id] = raw; score_vectors[row.module_id] = oriented
    for i, sid in enumerate(sample_ids):
        score_rows.append({
            "module_id": row.module_id, "sample_id": sid, "group": str(groups[sid]),
            "biological_replicate": manifest.loc[manifest.sample_id.eq(sid), "biological_replicate"].iloc[0],
            "n_measured_core_genes": len(genes), "raw_module_score": raw[i],
            "standardized_module_score": standardized[i], "human_oriented_module_score": oriented[i],
        })
scores = pd.DataFrame(score_rows)
scores.to_csv(OUT / "projection/GSE329125_sample_module_scores_v1.tsv", sep="\t", index=False)

effect_rows = []
for mid in FORMAL_MODULES:
    y = score_vectors[mid]; raw = raw_vectors[mid]
    residual_ss = 0.0
    for group in GROUPS:
        v = y[groups.to_numpy() == group]
        residual_ss += float(((v-v.mean())**2).sum())
    mse = residual_ss/(len(y)-len(GROUPS))
    for contrast, (ga, gb) in CONTRAST_GROUPS.items():
        ma, mb = groups.to_numpy() == ga, groups.to_numpy() == gb
        a, b = y[ma], y[mb]; ra, rb = raw[ma], raw[mb]
        diff = float(a.mean()-b.mean()); se = float(np.sqrt(mse*(1/len(a)+1/len(b))))
        t = diff/se if se > 0 else np.nan
        p = float(2*stats.t.sf(abs(t), df=8)) if np.isfinite(t) else np.nan
        g = hedges_g(a,b)
        rng = np.random.default_rng(seed(f"hET-score|{mid}|{contrast}"))
        bd, bg = [], []
        for _ in range(N_BOOT):
            aa = rng.choice(a,len(a),replace=True); bb = rng.choice(b,len(b),replace=True)
            bd.append(float(aa.mean()-bb.mean())); bg.append(hedges_g(aa,bb))
        dlo,dhi = ci(bd); glo,ghi = ci(bg)
        effect_rows.append({
            "module_id":mid,"contrast":contrast,"group_a":ga,"group_b":gb,"n_a":len(a),"n_b":len(b),
            "raw_score_mean_difference":float(ra.mean()-rb.mean()),"human_oriented_score_mean_difference":diff,
            "score_ci_low":dlo,"score_ci_high":dhi,"score_standard_error":se,"score_t":t,"score_p":p,
            "score_hedges_g":g,"score_hedges_g_ci_low":glo,"score_hedges_g_ci_high":ghi,
            "bootstrap_resamples":N_BOOT,"n_measured_core_genes":len(module_genes[mid]),
        })
effects = pd.DataFrame(effect_rows)
effects["score_fdr"] = effects.groupby("contrast",group_keys=False).score_p.apply(bh)
effects.to_csv(OUT / "projection/GSE329125_module_score_contrasts_v1.tsv",sep="\t",index=False)

fg = pd.concat([pd.read_csv(OUT/f"enrichment/{c}_two_module_fgsea.tsv",sep="\t") for c in CONTRAST_GROUPS],ignore_index=True)
fg.to_csv(OUT/"projection/GSE329125_complete_two_module_enrichment_v1.tsv",sep="\t",index=False)

diff = {c: pd.read_csv(OUT/f"differential/{c}_complete_limma.tsv.gz",sep="\t").set_index("human_gene_symbol") for c in CONTRAST_GROUPS}

validation_rows=[]; core_effect_rows=[]
for mid in FORMAL_MODULES:
    cov=coverage[coverage.module_id.eq(mid)].iloc[0]
    direction=membership.loc[membership.module_id.eq(mid),"direction"].iloc[0]; sign=1 if direction=="UP" else -1
    disease=effects[(effects.module_id==mid)&(effects.contrast=="HFPEF_VS_CTRL")].iloc[0]
    treat=effects[(effects.module_id==mid)&(effects.contrast=="SGLT2I_VS_HFPEF")].iloc[0]
    residual=effects[(effects.module_id==mid)&(effects.contrast=="SGLT2I_VS_CTRL")].iloc[0]
    fibro=effects[(effects.module_id==mid)&(effects.contrast=="FIBRO_VS_CTRL")].iloc[0]
    dfg=fg[(fg.module_id==mid)&(fg.contrast=="HFPEF_VS_CTRL")].iloc[0]
    tfg=fg[(fg.module_id==mid)&(fg.contrast=="SGLT2I_VS_HFPEF")].iloc[0]
    rfg=fg[(fg.module_id==mid)&(fg.contrast=="SGLT2I_VS_CTRL")].iloc[0]
    ffg=fg[(fg.module_id==mid)&(fg.contrast=="FIBRO_VS_CTRL")].iloc[0]
    genes=module_genes[mid]
    disease_gene=diff["HFPEF_VS_CTRL"].loc[genes]
    treat_gene=diff["SGLT2I_VS_HFPEF"].loc[genes]
    residual_gene=diff["SGLT2I_VS_CTRL"].loc[genes]
    disease_fraction=float((disease_gene.expression_difference*sign>0).mean())
    counter_fraction=float((treat_gene.expression_difference*sign<0).mean())
    further_fraction=float((treat_gene.expression_difference*sign>0).mean())
    for gene in genes:
        core_effect_rows.append({"module_id":mid,"human_gene_symbol":gene,
            "HFPEF_VS_CTRL_effect":disease_gene.loc[gene,"expression_difference"],
            "SGLT2I_VS_HFPEF_effect":treat_gene.loc[gene,"expression_difference"],
            "SGLT2I_VS_CTRL_effect":residual_gene.loc[gene,"expression_difference"],
            "human_direction":direction})
    c=score_vectors[mid][groups.to_numpy()=="CTRL"]; h=score_vectors[mid][groups.to_numpy()=="HFPEF"]
    tr=score_vectors[mid][groups.to_numpy()=="HFPEF_SGLT2I"]
    denom=abs(h.mean()-c.mean()); ri=1-abs(tr.mean()-c.mean())/denom if denom>0 else np.nan
    rng=np.random.default_rng(seed(f"hET-ri|{mid}")); rb=[]
    for _ in range(N_BOOT):
        cb=rng.choice(c,len(c),replace=True); hb=rng.choice(h,len(h),replace=True); tb=rng.choice(tr,len(tr),replace=True)
        db=abs(hb.mean()-cb.mean())
        if db>1e-12: rb.append(1-abs(tb.mean()-cb.mean())/db)
    rilo,rihi=ci(rb)
    d_nes=float(dfg.NES*sign); t_nes=float(tfg.NES*sign); r_nes=float(rfg.NES*sign); f_nes=float(ffg.NES*sign)
    conserved=(disease.human_oriented_score_mean_difference>0 and d_nes>0 and disease_fraction>=.55 and
               (abs(disease.score_hedges_g)>=.50 or dfg.padj<=.25))
    if cov.coverage_status!="HET_COVERAGE_PASS" or len(genes)<15 or not np.isfinite(t_nes): cls="HET_NOT_EVALUABLE"
    elif not conserved: cls="HET_MODEL_NOT_CONSERVED"
    elif (treat.human_oriented_score_mean_difference<0 and treat.score_hedges_g<=-.50 and t_nes<0 and
          counter_fraction>=.55 and ri>0 and (treat.score_hedges_g_ci_high<0 or tfg.padj<=.25)):
        cls="HET_CONCORDANT_COUNTER_REMODELING"
    elif (treat.human_oriented_score_mean_difference>0 and treat.score_hedges_g>=.50 and t_nes>0 and
          further_fraction>=.55 and ri<0 and (treat.score_hedges_g_ci_low>0 or tfg.padj<=.25)):
        cls="HET_DISCORDANT"
    else: cls="HET_CONCORDANT_PERSISTENCE"
    validation_rows.append({
        "module_id":mid,"original_anchor":display.loc[mid,"original_anchor"],"display_label":display.loc[mid,"display_label"],
        "human_direction":direction,"total_frozen_core_genes":cov.total_frozen_core_genes,
        "measured_core_genes":len(genes),"coverage_fraction":cov.coverage_fraction,"coverage_status":cov.coverage_status,
        "disease_score_difference_oriented":disease.human_oriented_score_mean_difference,"disease_score_ci_low":disease.score_ci_low,
        "disease_score_ci_high":disease.score_ci_high,"disease_score_hedges_g":disease.score_hedges_g,
        "disease_score_hedges_g_ci_low":disease.score_hedges_g_ci_low,"disease_score_hedges_g_ci_high":disease.score_hedges_g_ci_high,
        "disease_score_p":disease.score_p,"disease_score_fdr":disease.score_fdr,"disease_enrichment_NES":dfg.NES,
        "disease_enrichment_oriented_NES":d_nes,"disease_enrichment_p":dfg.pval,"disease_enrichment_fdr":dfg.padj,
        "disease_directional_core_gene_fraction":disease_fraction,
        "treatment_score_difference_raw":treat.raw_score_mean_difference,"treatment_score_difference_oriented":treat.human_oriented_score_mean_difference,
        "treatment_score_ci_low":treat.score_ci_low,"treatment_score_ci_high":treat.score_ci_high,
        "treatment_score_hedges_g":treat.score_hedges_g,"treatment_score_hedges_g_ci_low":treat.score_hedges_g_ci_low,
        "treatment_score_hedges_g_ci_high":treat.score_hedges_g_ci_high,"treatment_score_p":treat.score_p,"treatment_score_fdr":treat.score_fdr,
        "treatment_enrichment_NES":tfg.NES,"treatment_enrichment_oriented_NES":t_nes,"treatment_enrichment_p":tfg.pval,
        "treatment_enrichment_fdr":tfg.padj,"treatment_counterdirection_core_gene_fraction":counter_fraction,
        "treatment_further_disease_core_gene_fraction":further_fraction,
        "treated_control_residual_score_oriented":residual.human_oriented_score_mean_difference,
        "treated_control_residual_score_ci_low":residual.score_ci_low,"treated_control_residual_score_ci_high":residual.score_ci_high,
        "treated_control_residual_score_hedges_g":residual.score_hedges_g,"treated_control_residual_score_p":residual.score_p,
        "treated_control_residual_score_fdr":residual.score_fdr,"treated_control_residual_enrichment_oriented_NES":r_nes,
        "treated_control_residual_enrichment_fdr":rfg.padj,"hET_restoration_index":ri,"hET_restoration_index_ci_low":rilo,
        "hET_restoration_index_ci_high":rihi,"fibro_score_difference_oriented":fibro.human_oriented_score_mean_difference,
        "fibro_enrichment_oriented_NES":f_nes,"fibro_enrichment_fdr":ffg.padj,
        "disease_model_conserved":conserved,"hET_pharmacology_class":cls,
        "classification_rule_version":"HFpEF_phase4_method_implementation_lock_v1","GSE249412_accessed":False})

validation=pd.DataFrame(validation_rows)
validation.to_csv(ROOT/"metadata/HFpEF_hET_validation_v1.tsv",sep="\t",index=False)
core_effects=pd.DataFrame(core_effect_rows)
core_effects.to_csv(OUT/"projection/GSE329125_complete_core_gene_effects_v1.tsv",sep="\t",index=False)

# Frozen mouse–human empagliflozin concordance, including per-gene common-core signs.
orth=pd.read_csv(ROOT/"metadata/HFpEF_human_mouse_ortholog_map_v1.tsv",sep="\t")
orth=orth[orth.one_to_one_status.eq(True)][["human_gene_symbol","mouse_gene_symbols"]].drop_duplicates("human_gene_symbol")
mouse_diff=pd.read_csv(ROOT/"results/phase3/differential/EMPA_VS_VEHICLE_genome_wide_limma_voom.tsv.gz",sep="\t")
cross_rows=[]; cross_gene_rows=[]
for mid in FORMAL_MODULES:
    h=validation[validation.module_id.eq(mid)].iloc[0]; m=phase3_primary[phase3_primary.module_id.eq(mid)].iloc[0]
    core_h=core_effects[core_effects.module_id.eq(mid)][["human_gene_symbol","SGLT2I_VS_HFPEF_effect"]]
    paired=core_h.merge(orth,on="human_gene_symbol").merge(mouse_diff[["mouse_gene_symbol","log2FC"]],left_on="mouse_gene_symbols",right_on="mouse_gene_symbol")
    paired=paired.dropna(subset=["SGLT2I_VS_HFPEF_effect","log2FC"])
    sign_conc=float((np.sign(paired.SGLT2I_VS_HFPEF_effect)==np.sign(paired.log2FC)).mean()) if len(paired) else np.nan
    for r in paired.itertuples(index=False):
        cross_gene_rows.append({"module_id":mid,"human_gene_symbol":r.human_gene_symbol,"mouse_gene_symbol":r.mouse_gene_symbol,
            "hET_SGLT2I_effect":r.SGLT2I_VS_HFPEF_effect,"mouse_empagliflozin_effect":r.log2FC,
            "effect_sign_concordant":np.sign(r.SGLT2I_VS_HFPEF_effect)==np.sign(r.log2FC)})
    comps={
        "disease_direction_both":h.disease_score_difference_oriented>0 and m.disease_score_difference_oriented>0,
        "score_counterdirection_both":h.treatment_score_difference_oriented<0 and m.treatment_score_difference_oriented<0,
        "enrichment_counterdirection_both":h.treatment_enrichment_oriented_NES<0 and m.treatment_enrichment_oriented_NES<0,
        "positive_RI_both":h.hET_restoration_index>0 and m.restoration_index>0,
        "core_gene_effect_sign_concordance_pass":len(paired)>=10 and sign_conc>=.60,
    }
    ncomp=sum(comps.values())
    missing=h.coverage_status!="HET_COVERAGE_PASS" or len(paired)<10
    score_opposed=np.sign(h.treatment_score_difference_oriented)!=np.sign(m.treatment_score_difference_oriented) and abs(h.treatment_score_hedges_g)>=.5 and abs(m.treatment_score_hedges_g)>=.5
    enrich_opposed=np.sign(h.treatment_enrichment_oriented_NES)!=np.sign(m.treatment_enrichment_oriented_NES) and h.treatment_enrichment_fdr<=.25 and m.treatment_enrichment_fdr<=.25
    if missing: ccls="NOT_EVALUABLE"
    elif ncomp>=4 and h.hET_pharmacology_class=="HET_CONCORDANT_COUNTER_REMODELING" and not score_opposed and not enrich_opposed: ccls="CROSS_SYSTEM_CONCORDANT"
    elif (score_opposed or enrich_opposed) and ncomp<=2: ccls="CROSS_SYSTEM_DISCORDANT"
    elif ncomp>=2 and not (score_opposed or enrich_opposed): ccls="PARTIAL_CONCORDANCE"
    else: ccls="NOT_EVALUABLE"
    cross_rows.append({"module_id":mid,"display_label":h.display_label,"mouse_phase3_class":m.treatment_classification,
        "hET_phase4_class":h.hET_pharmacology_class,"common_one_to_one_core_genes":len(paired),
        "core_gene_effect_sign_concordance":sign_conc,**comps,"n_components_pass":ncomp,
        "cross_system_classification":ccls,"classification_rule_version":"HFpEF_phase4_method_implementation_lock_v1",
        "GSE249412_accessed":False})
cross=pd.DataFrame(cross_rows)
cross.to_csv(ROOT/"metadata/HFpEF_cross_system_pharmacology_v1.tsv",sep="\t",index=False)
pd.DataFrame(cross_gene_rows).to_csv(OUT/"projection/mouse_hET_common_core_gene_effects_v1.tsv",sep="\t",index=False)

# Frozen Phase 5 gate across the four Phase 3 primary modules.
gate_rows=[]
for r in phase4_gate.itertuples(index=False):
    m=phase3_primary[phase3_primary.module_id.eq(r.module_id)].iloc[0]
    p3_counter=m.treatment_score_difference_oriented<0 and m.treatment_enrichment_oriented_NES<0 and m.restoration_index>0
    if r.phase4_hET_eligibility in {"HET_PRIMARY","HET_SUPPORTING"}:
        h=validation[validation.module_id.eq(r.module_id)].iloc[0]; c=cross[cross.module_id.eq(r.module_id)].iloc[0]
        if p3_counter and h.hET_pharmacology_class=="HET_CONCORDANT_COUNTER_REMODELING" and c.cross_system_classification in {"CROSS_SYSTEM_CONCORDANT","PARTIAL_CONCORDANCE"}:
            status="SNRNA_PRIMARY"; basis="PATIENT_MODEL_MOUSE_TREATMENT_HET_COUNTER_CHAIN"
        elif c.cross_system_classification!="CROSS_SYSTEM_DISCORDANT" and (p3_counter or h.hET_pharmacology_class in {"HET_CONCORDANT_COUNTER_REMODELING","HET_CONCORDANT_PERSISTENCE"} or c.cross_system_classification=="PARTIAL_CONCORDANCE"):
            status="SNRNA_SUPPORTING"; basis="DIRECTIONAL_OR_PERSISTENT_MULTI_STAGE_EVIDENCE"
        else: status="NOT_ELIGIBLE_SNRNA"; basis="NO_NONDISCORDANT_MULTI_STAGE_LOCALIZATION_QUESTION"
        hclass=h.hET_pharmacology_class; cclass=c.cross_system_classification
    else:
        status="NOT_ELIGIBLE_SNRNA"; basis="PRE_FROZEN_NOT_ELIGIBLE_HET_NO_PHASE4_RESULT"; hclass="NOT_TESTED_PHASE4"; cclass="NOT_TESTED_PHASE4"
    gate_rows.append({"module_id":r.module_id,"phase2_cross_model_consensus":m.phase2_cross_model_consensus,
        "phase3_empagliflozin_class":m.treatment_classification,"phase3_two_layer_counterdirection_positive_RI":p3_counter,
        "phase4_hET_eligibility":r.phase4_hET_eligibility,"phase4_hET_class":hclass,"cross_system_class":cclass,
        "phase5_snRNA_eligibility":status,"eligibility_basis":basis,
        "eligibility_rule_version":"HFpEF_phase4_method_implementation_lock_v1","GSE249412_result_accessed":False})
phase5=pd.DataFrame(gate_rows)
phase5.to_csv(ROOT/"metadata/HFpEF_phase5_snRNA_eligibility_v1.tsv",sep="\t",index=False)

strong=((validation.hET_pharmacology_class=="HET_CONCORDANT_COUNTER_REMODELING") & (cross.set_index("module_id").loc[validation.module_id,"cross_system_classification"].to_numpy()=="CROSS_SYSTEM_CONCORDANT")).any()
limited=((validation.hET_pharmacology_class=="HET_CONCORDANT_COUNTER_REMODELING") & cross.set_index("module_id").loc[validation.module_id,"cross_system_classification"].isin(["PARTIAL_CONCORDANCE","CROSS_SYSTEM_CONCORDANT"]).to_numpy()).any() or ((validation.hET_pharmacology_class=="HET_CONCORDANT_PERSISTENCE") & cross.set_index("module_id").loc[validation.module_id,"cross_system_classification"].isin(["PARTIAL_CONCORDANCE","CROSS_SYSTEM_CONCORDANT"]).to_numpy()).any()
verdict="HET_VALIDATION_STRONG_PASS" if strong else ("HET_VALIDATION_LIMITED_PASS" if limited else "HET_VALIDATION_FAIL")
summary={"verdict":verdict,"formal_modules":2,"hET_classification_counts":validation.hET_pharmacology_class.value_counts().to_dict(),
    "cross_system_counts":cross.cross_system_classification.value_counts().to_dict(),"phase5_eligibility_counts":phase5.phase5_snRNA_eligibility.value_counts().to_dict(),
    "GSE249412_accessed":False,"phase5_started":False}
(OUT/"phase4_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary,indent=2))
