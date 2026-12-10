"""S9 null calibration and S10 unresolved mapping; reuse saved results only.
S11 independent validation is drawn only if complete all-26 results exist.
Python / SciencePlots no-latex / Marsilea. No new inference in plotting.
"""
from pathlib import Path
import json,shutil
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import scienceplots,marsilea as ma,marsilea.plotter as mp
from PIL import Image
O=Path(__file__).resolve().parents[1];root=O.parents[1];R2=root/'07_返修/run_20261104_core_v2';R3=root/'07_返修/run_20261105_round3_delivery';F=O/'03_figures'
for n in ['panels','source_data','scripts','qa']:(F/n).mkdir(exist_ok=True)
plt.style.use(['science','no-latex']);plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.labelsize':7,'axes.titlesize':7.5,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'axes.linewidth':.6,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'xtick.minor.visible':False,'ytick.minor.visible':False,'xtick.top':False,'ytick.right':False,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','savefig.bbox':None})
def export(f,name,panel_axes=None):
 f.savefig(F/(name+'.pdf'));f.savefig(F/(name+'.svg'));f.savefig(F/(name+'_preview.png'),dpi=180)
 f.savefig(F/'qa'/(name+'_600dpi.png'),dpi=600)
 with Image.open(F/'qa'/(name+'_600dpi.png')) as im:im.convert('RGB').save(F/(name+'_600dpi.tiff'),compression='tiff_lzw',dpi=(600,600))
 f.canvas.draw()
 for i,ax in enumerate(panel_axes or []):
  box=ax.get_tightbbox(f.canvas.get_renderer()).transformed(f.dpi_scale_trans.inverted()).expanded(1.03,1.08)
  f.savefig(F/'panels'/f'{name}_{chr(97+i)}.pdf',bbox_inches=box)
 plt.close(f)
read=lambda p:pd.read_csv(p,sep='\t')
joint=read(R2/'02_permutation/joint_null_999.tsv');exact=read(R2/'02_permutation/GSE249409_module_results.tsv');exact_counts=exact.assign(high=exact.classification.eq('HIGH_FIDELITY')).groupby('draw').high.sum();assert len(exact_counts)==252
ident=read(R3/'05_supplementary/R3_Identity.tsv');mods=read(O/'02_validation/frozen_26_modules.tsv');ident=ident.set_index('module_id').loc[mods.module_id].reset_index()
fig,axs=plt.subplots(2,3,figsize=(183/25.4,148/25.4));fig.subplots_adjust(left=.075,right=.985,bottom=.18,top=.925,hspace=.66,wspace=.44)
items=[(exact_counts,3,'GSE249409 High','Exact P = 0.00794'),(joint.HIGH_FIDELITY,5,'Global High','P = 0.012; q = 0.072'),(joint.PARTIAL_FIDELITY,23,'Global Partial','P = 0.521'),(joint.SUPPORTED,28,'Global support','P = 0.284'),(joint.CONSENSUS,5,'Cross-class consensus','P = 0.081')]
binsource=[]
for k,(vals,obs,title,ptext) in enumerate(items):
 ax=axs.flat[k];v=np.asarray(vals);ticks=np.arange(v.min(),max(v.max(),obs)+1);freq=np.array([(v==x).sum() for x in ticks]);ax.bar(ticks,freq/len(v),width=.83,color='#7894A3',edgecolor='white',lw=.35)
 ax.axvline(obs,color='#D55E00',lw=1.2,label='Observed');ax.set_title(title,loc='left');ax.set_ylabel('Allocation frequency');ax.set_xlabel('Classified count')
 # Keep the first two annotations clear of their observed-count lines.
 ax.text(.03 if k<2 else .98,.95,ptext,ha='left' if k<2 else 'right',va='top',transform=ax.transAxes,fontsize=6.5);ax.set_ylim(0,max(freq/len(v))*1.32);ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True,nbins=5));ax.text(-.17,1.16,chr(97+k),fontweight='bold',fontsize=9,transform=ax.transAxes)
 binsource.extend(dict(panel=chr(97+k),metric=title,count=int(x),allocations=int(n),frequency=n/len(v),observed=obs,n_allocations=len(v)) for x,n in zip(ticks,freq))
ax=axs.flat[5];classes=['HIGH_FIDELITY','PARTIAL_FIDELITY','DISCORDANT','NOT_EVALUABLE'];old=np.array([5,23,38,12]);alt=old.copy();
for i,c in enumerate(classes):alt[i]+=int(ident.classification_reversed.eq(c).sum()-ident.classification_original.eq(c).sum())
assert list(alt)==[4,32,30,12]
for i,c in enumerate(classes):ax.plot([0,1],[old[i],alt[i]],color=['#0072B2','#E69F00','#8D6B73','#A7A9AC'][i],marker='o',lw=1,ms=3.5,label=['High','Partial','Discordant','Not evaluable'][i])
ax.set_xticks([0,1],['Prefix','Alternative']);ax.set_xlim(-.13,1.13);ax.set_ylim(0,42);ax.set_ylabel('Comparisons across 3 datasets');ax.set_title('GSE236584 mapping',loc='left');ax.text(-.17,1.16,'f',fontweight='bold',fontsize=9,transform=ax.transAxes);ax.legend(loc='upper center',bbox_to_anchor=(.45,-.28),ncol=2,columnspacing=.7,handlelength=1.2)
fig.legend([plt.Line2D([0],[0],color='#D55E00',lw=1.2)],['Observed count (a–e)'],loc='lower left',bbox_to_anchor=(.07,.045),handlelength=1.5)
export(fig,'FigureS9_saved_label_nulls',list(axs.flat));pd.DataFrame(binsource).to_csv(F/'source_data/FigureS9_null_frequencies.tsv',sep='\t',index=False);pd.DataFrame({'class':classes,'prefix':old,'alternative':alt}).to_csv(F/'source_data/FigureS9_mapping_counts.tsv',sep='\t',index=False)
# Fixed rows and true discovery provenance; no clustering or new score.
class_short={'HIGH_FIDELITY':'High','PARTIAL_FIDELITY':'Partial','DISCORDANT':'Discordant','NOT_EVALUABLE':'Not evaluable'}
cl=ident[['classification_original','classification_reversed']].replace(class_short).to_numpy();cons=np.array([['Yes' if x=='PAN_MODEL_CONSERVED' else 'NA' if x=='NOT_EVALUABLE' else 'No' for x in row] for row in ident[['consensus_original','consensus_reversed']].to_numpy()])
assert sum(cons[:,0]=='Yes')==5 and sum(cons[:,1]=='Yes')==4 and not np.any((cons[:,0]=='Yes')&(cons[:,1]=='Yes'))
palette={'High':'#0072B2','Partial':'#E6B450','Discordant':'#B58B95','Not evaluable':'#D7DADD'};cp={'Yes':'#009E73','No':'#F0F0F0','NA':'#D7DADD'}
a=ma.CatHeatmap(cl,palette=palette,width=1.45,height=5.75,linewidth=.7,name='classes',legend=True)
a.add_left(mp.Labels(mods.module_id.str.replace('HFPM_','',regex=False),fontsize=7),size=1.38,pad=.05)
ct=list(mods.cell_type);ctpal={c:col for c,col in zip(dict.fromkeys(ct),['#0072B2','#009E73','#E69F00','#CC79A7','#56B4E9'])}
a.add_left(mp.Colors(ct,palette=ctpal,legend_kws={'title':'Discovery lineage','fontsize':6.5}),size=.07,pad=.04)
a.add_top(mp.Labels(['Prefix','Alternative'],fontsize=7),size=.25,pad=.06);a.add_title(top='a  GSE236584 class',pad=.18,fontsize=8,fontweight='bold')
b=ma.CatHeatmap(cons,palette=cp,width=1.45,height=5.75,linewidth=.7,name='consensus',legend=True)
b.add_top(mp.Labels(['Prefix','Alternative'],fontsize=7),size=.25,pad=.06);b.add_title(top='b  Cross-class consensus',pad=.18,fontsize=8,fontweight='bold')
combo=ma.base.CompositeBoard(a,margin=.16);combo.append('right',b,pad=.20);combo.add_legends('right',pad=.16,stack_by='col',stack_size=3,legend_spacing=12);combo.render();fig=combo.figure
# Exact final width; scale all canvas dimensions proportionally, preserving rows.
w,h=fig.get_size_inches();fig.set_size_inches(183/25.4,h*(183/25.4)/w)
export(fig,'FigureS10_unresolved_mapping');shutil.copy2(F/'FigureS10_unresolved_mapping.pdf',F/'panels/FigureS10_ab.pdf');ident.to_csv(F/'source_data/FigureS10_all_mapping_evidence.tsv',sep='\t',index=False)
validation=O/'02_validation/Inacio_all26_module_validation.tsv'
if validation.exists():
 d=read(validation);assert len(d)==26;adjusted=read(O/'02_validation/Inacio_clinical_sensitivity.tsv');adj=adjusted[adjusted.model.eq('age')].set_index('module_id').loc[d.module_id].reset_index();fig,axs=plt.subplots(1,2,sharey=True,figsize=(183/25.4,190/25.4));fig.subplots_adjust(left=.25,right=.98,bottom=.12,top=.94,wspace=.18)
 limits=pd.concat([d[['ci_low','ci_high']],adj[['ci_low','ci_high']]])
 lo=limits.ci_low.min();hi=limits.ci_high.max();pad=(hi-lo)*.07
 for k,(ax,data,title) in enumerate(zip(axs,[d,adj],['Primary Welch comparison','Age-adjusted OLS'])):
  for i,r in enumerate(data.itertuples()):
   if r.status=='NOT_EVALUABLE':ax.text(.985,i,'NA',transform=ax.get_yaxis_transform(),ha='right',va='center',color='#666666');continue
   col='#0072B2' if r.effect>=0 else '#D55E00';ax.plot([r.ci_low,r.ci_high],[i,i],c=col,lw=.8);ax.plot(r.effect,i,'o',mfc=col if r.BH_q<.05 else 'white',mec=col,ms=3.5)
  ax.axvline(0,c='#8B9295',lw=.6,ls='--');ax.set_xlim(lo-pad,hi+pad);ax.set_yticks(range(len(d)),d.module_id.str.replace('HFPM_','',regex=False));ax.set_title(title,loc='left');ax.set_xlabel('HFpEF (n=6) − AS (n=4)\nOriented score (95% interval)');ax.text(-.08,1.04,chr(97+k),fontweight='bold',fontsize=9,transform=ax.transAxes)
 axs[0].invert_yaxis();fig.legend([plt.Line2D([0],[0],marker='o',mfc='white',mec='#555555',lw=0),plt.Line2D([0],[0],marker='o',mfc='#555555',mec='#555555',lw=0)],['BH q ≥ 0.05','BH q < 0.05'],loc='lower center',ncol=2,bbox_to_anchor=(.62,.015));export(fig,'FigureS11_independent_Inacio',list(axs));shutil.copy2(validation,F/'source_data/FigureS11_all26.tsv');shutil.copy2(O/'02_validation/Inacio_clinical_sensitivity.tsv',F/'source_data/FigureS11_all_adjusted.tsv')
shutil.copy2(__file__,F/'scripts'/Path(__file__).name)
(F/'qa/design_and_reference_record.md').write_text('''# Figure evidence and design record
S9 reuses saved exact and Monte Carlo allocation results; no new label draws or tests. It shows both exploratory enrichment and null-compatible Partial/support/consensus. S10 displays all 26 fixed modules, both unresolved mappings, actual four-class categories and cross-class consensus; NA is separate. MODEL_CLASS_CONSERVED is not PAN_MODEL_CONSERVED. No clustering, ranking, continuous coding of categories or new composite.
Main Figure 3 is retained following the explicit user selection. Gallery session hfpef_r4_20261105_matrix was queried and six candidate previews actually viewed. HEAT-8F4CB883CB was a usable annotated heatmap; row/column annotation structure informed S10. Dendrogram, rainbow colors, stars and clustering were inapplicable. Four candidates were misclassified/unusable; HEAT-6646617371 was an unhelpful dense correlation map. Assistant assessments are not human likes. Exported bundle has no selected references because the user did not select a candidate.
Python Matplotlib, SciencePlots science/no-latex and Pillow are used for all exports; Marsilea is actually used for the compound categorical matrix. No free scatter labels require adjustText. Arial, PDF type42, SVG editable text, provisional183mm width. Final exported pages are separately inspected for scientific fidelity, readability and format. Technical compliance is not a user design approval or journal certification.
''',encoding='utf-8')
print('Exported new supplementary figures; main Figure 3 unchanged.')
