"""Python-only simple quantitative supplementary panels; no new fitting.
S6: n=3 hEHT observations show uncertainty, not established non-conservation.
S7: three fixed extra modules show broad-compartment correspondence at n=2/group.
S8: frozen HFpEF-derived modules are also associated with HFrEF.
Provisional183mm width; Arial7pt; native PDF/SVG and600dpiRGB/LZW TIFF.
"""
from pathlib import Path
import shutil,json
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scienceplots
from PIL import Image
root=Path(__file__).resolve().parents[3];o=root/'07_返修/run_20261105_round3_delivery';out=o/'figures'
for n in ['panels','source_data','qa','scripts']:(out/n).mkdir(exist_ok=True)
plt.style.use(['science','no-latex']);plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'axes.titlesize':8,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'axes.linewidth':.6,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'xtick.minor.visible':False,'ytick.minor.visible':False,'xtick.top':False,'ytick.right':False,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','savefig.bbox':None})
def export(f,name):
    f.savefig(out/(name+'.pdf'));f.savefig(out/(name+'.svg'));f.savefig(out/(name+'_preview.png'),dpi=180)
    f.canvas.draw();rgba=np.asarray(f.canvas.buffer_rgba())
    f.savefig(out/'qa'/(name+'_600dpi.png'),dpi=600)
    with Image.open(out/'qa'/(name+'_600dpi.png')) as im:im.convert('RGB').save(out/(name+'_600dpi.tiff'),compression='tiff_lzw',dpi=(600,600))
    for i,ax in enumerate(f.axes):
        bbox=ax.get_tightbbox(f.canvas.get_renderer()).transformed(f.dpi_scale_trans.inverted()).expanded(1.04,1.10)
        f.savefig(out/'panels'/f'{name}_{chr(97+i)}.pdf',bbox_inches=bbox)
    plt.close(f)
read=lambda p:pd.read_csv(p,sep='\t')
s=read(o/'01_hEHT/individual_tissue_scores.tsv');mods=['HFPM_CM_DOWN_014','HFPM_EC1_DOWN_008'];groups=['CTRL','HFPEF','HFPEF_SGLT2I'];colors=['#687F8C','#D19B63','#4F8D83']
f,axs=plt.subplots(1,2,figsize=(183/25.4,80/25.4));f.subplots_adjust(left=.09,right=.98,bottom=.22,top=.87,wspace=.35)
for k,(ax,m,title) in enumerate(zip(axs,mods,['Mitochondrial program','RNA-processing program'])):
    for i,g in enumerate(groups):
        d=s[(s.module_id==m)&(s.group==g)].sort_values('sample_id');y=d.human_oriented_module_score.to_numpy();ax.scatter(i+np.linspace(-.1,.1,len(y)),y,s=28,c=colors[i],edgecolor='white',lw=.4,zorder=3);ax.hlines(y.mean(),i-.22,i+.22,color=colors[i],lw=1.6)
    ax.axhline(0,c='#A5AFB4',lw=.55,ls='--');ax.set_xticks(range(3),['Control','HFpEF-like','+Empagliflozin']);ax.set_ylabel('Human-oriented module score');ax.set_title(title,loc='left');ax.text(-.15,1.1,chr(97+k),transform=ax.transAxes,fontweight='bold',fontsize=9)
export(f,'FigureS6_hEHT_individual_tissues')
shutil.copy2(o/'01_hEHT/individual_tissue_scores.tsv',out/'source_data/FigureS6.tsv')
e=read(o/'02_cell_resolved/additional_module_effects.tsv');focus=[('HFPM_EC1_DOWN_008','Endothelial','Endothelial RNA processing'),('HFPM_FB_DOWN_001','Fibroblast','Fibroblast proteostasis'),('HFPM_FB_DOWN_003','Fibroblast','Fibroblast MYC-linked processing')]
f,axs=plt.subplots(3,1,figsize=(183/25.4,150/25.4));f.subplots_adjust(left=.28,right=.97,bottom=.09,top=.93,hspace=.70)
for j,(ax,(m,ct,title)) in enumerate(zip(axs,focus)):
    d=e[(e.module_id==m)&(e.cell_type==ct)].set_index('contrast').loc[['disease','empagliflozin','TYA018']]
    ax.errorbar(d.mean_difference,np.arange(3),xerr=[d.mean_difference-d.welch_ci_low,d.welch_ci_high-d.mean_difference],fmt='o',ms=4,color='#416C83',lw=.8,capsize=2)
    ax.axvline(0,c='#A5AFB4',lw=.6,ls='--');ax.set_yticks(range(3),['Disease − control','Empagliflozin − vehicle','TYA-018 − vehicle']);ax.invert_yaxis();ax.set_title(title,loc='left');ax.set_xlabel('Human-oriented mean difference (95% Welch interval)');ax.text(-.32,1.10,chr(97+j),transform=ax.transAxes,fontweight='bold',fontsize=9)
export(f,'FigureS7_additional_matched_modules');shutil.copy2(o/'02_cell_resolved/additional_module_effects.tsv',out/'source_data/FigureS7_all54_effects.tsv')
d=read(o/'04_literature_specificity/HFrEF_fixed_module_context.tsv');f,ax=plt.subplots(figsize=(183/25.4,195/25.4));f.subplots_adjust(left=.29,right=.97,bottom=.09,top=.97)
for i,r in enumerate(d.itertuples()):
    ax.plot([r.ci_low,r.ci_high],[i,i],c='#507B91',lw=.8);ax.plot(r.effect,i,'o',mfc='#507B91' if r.BH_q<.05 else 'white',mec='#507B91',ms=4)
ax.axvline(0,c='#A5AFB4',lw=.6,ls='--');ax.set_yticks(range(len(d)),d.module_id.str.replace('HFPM_','',regex=False));ax.invert_yaxis();ax.set_xlabel('HFrEF − control, human-oriented score (95% CI)')
export(f,'FigureS8_HFrEF_context');shutil.copy2(o/'04_literature_specificity/HFrEF_fixed_module_context.tsv',out/'source_data/FigureS8.tsv')
legend='''# Supplementary figure legends

Figure S6. Individual hEHT observations. a, Frozen mitochondrial module. b, Frozen RNA-processing module. Every point is one tissue, n=3/group; short horizontal marks show group means. All tissues are retained. These are existing human-oriented, gene-standardized scores, with their original12-tissue reference including the Fibro context group. Empagliflozin concentration was1micromolar; disease-medium loading lasted two weeks. Formal interval and leave-one-tissue results are in TableR9. No functional measurement was newly performed.

Figure S7. Additional fixed-module projections into matched broad cell compartments. a, RNA-processing module in endothelial nuclei. b, Proteostasis module in fibroblast nuclei. c, MYC-linked processing module in fibroblast nuclei. Original fixed cores contribute48,18and15mouse genes, respectively, with frozen annotation/barcodes. Points are differences of animal means, lines are95%Welch intervals, n=2animals/group. Disease contrasts use vehicle minus control; drug contrasts use drug minus vehicle. No nucleus-level inference or independent replication is implied. Full18coverage results and54contrasts, including not-evaluable lymphoid projections, appear in TablesR11–R12.

Figure S8. HFrEF specificity context. All26fixed HFpEF-derived modules are shown in original module order. Public right-ventricular-septal counts from30HFrEF patients and24controls were TMM/voom normalized; module scores use measured frozen-core gene z values and original human direction. Points are age/sex-adjusted differences, lines95%t intervals; filled circles denote BHq<0.05across26tests. The sample is bulk myocardium; cell-type labels denote human discovery provenance. Controls share the discovery biobank, so this is a specificity context and not independent HFpEF validation.
'''
(out/'FIGURE_LEGENDS_中英文.md').write_text(legend+'\n中文核对：S6保留全部组织及异常观测，不证明不保守；S7动物为重复，所有覆盖不足项留表，非细胞内因果；S8展示共享HFrEF状态，不作独立HFpEF验证。\n',encoding='utf-8')
(out/'qa/design_contract.md').write_text('Python; simple independent quantitative supplementary panels, not complex heatmap redesign. Scientific conclusions and units in script/legends. Matplotlib+SciencePlots(no-latex)+Pillow; GridSpec/subplots. No Marsilea/adjustText needed for categorical axes without free labels. No new figure-gallery bundle or user style preference claimed. Provisional183mm general journal size. Statistical source/NA/interval checks separate from export and visual review.\n',encoding='utf-8')
print('Exported S6,S7,S8 with source data, individual vector panels and600dpiRGB/LZW TIFF.')
