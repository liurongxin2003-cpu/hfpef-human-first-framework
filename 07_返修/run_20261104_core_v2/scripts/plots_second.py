from pathlib import Path
import io,json
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scienceplots
from PIL import Image
O=Path(__file__).resolve().parents[1];P=O/'panels';S=O/'source_data';S.mkdir(exist_ok=True);Q=O/'qa'
plt.style.use(['science','no-latex']);plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'xtick.top':False,'ytick.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
exports=[]
def save(fig,name,left=.23):
 fig.subplots_adjust(left=left,bottom=.23,right=.97,top=.94)
 for f in ['pdf','svg']:fig.savefig(P/f'{name}.{f}')
 fig.savefig(P/f'{name}.png',dpi=180);buf=io.BytesIO();fig.savefig(buf,format='png',dpi=600);buf.seek(0);im=Image.open(buf).convert('RGB');im.save(P/f'{name}.tif',dpi=(600,600),compression='tiff_lzw')
 exports.append(dict(name=name,pixels=im.size,dpi=600,mode='RGB',compression='LZW'));plt.close(fig)
def data(d,n):d.to_csv(S/(n+'.tsv'),sep='\t',index=False)
rr=pd.read_csv(O/'02_permutation/GSE249409_module_results.tsv',sep='\t');ct=rr.groupby('draw').classification.apply(lambda s:int(s.eq('HIGH_FIDELITY').sum())).rename('High_count').reset_index();data(ct,'exact_GSE249409')
fig,ax=plt.subplots(figsize=(89/25.4,70/25.4));ax.hist(ct.High_count,bins=np.arange(-.5,4.5),color='.65',edgecolor='white');ax.axvline(3,color='#D55E00',lw=1,label='Observed: 3');ax.set(xticks=[0,1,2,3],xlabel='High Fidelity count',ylabel='Allocations (all 252)');ax.legend(fontsize=6);save(fig,'exact_GSE249409_High')
j=pd.read_csv(O/'02_permutation/joint_null_999.tsv',sep='\t');data(j,'joint_null_999')
fig,ax=plt.subplots(figsize=(89/25.4,70/25.4));ax.hist(j.HIGH_FIDELITY,bins=np.arange(-.5,max(j.HIGH_FIDELITY.max(),5)+1.5),color='.65',edgecolor='white');ax.axvline(5,ymax=.80,color='#D55E00',lw=1,label='Original mapping: 5');ax.axvline(4,ymax=.80,color='#0072B2',lw=1,ls='--',label='Alternative mapping: 4');ax.set(xlabel='High Fidelity count',ylabel='Joint allocations (n=999)');ax.legend(fontsize=5.5);save(fig,'joint_High_null')
st=pd.read_csv(O/'03_score_sensitivity/original_High_stability.tsv',sep='\t');st=st[st.identity.eq('matrix_prefix_original')];data(st,'High_stability')
fig,ax=plt.subplots(figsize=(183/25.4,70/25.4));y=np.arange(len(st));ax.scatter(st.high_count,y,c='#0072B2',s=20);labels=[r.module_id.replace('HFPM_','')+' | '+r.dataset for r in st.itertuples()];ax.set(yticks=y,yticklabels=labels,xlim=(-5,275),xlabel='Settings retaining High (253 tested)');ax.axvline(253,color='.7',lw=.6,ls=':')
for r,yy in zip(st.itertuples(),y):ax.text(r.high_count+4,yy,f'{r.high_count}/253',va='center',fontsize=6.5)
save(fig,'High_threshold_weight_stability',left=.32)
iv=pd.read_csv(O/'04_unified_reference/disease_effect_intervals.tsv',sep='\t')
for mid in ['HFPM_EC1_DOWN_008','HFPM_FB_DOWN_001']:
 a=iv[iv.module_id.eq(mid)].set_index('scenario').loc[['phase2_native_16','phase3_original_38','unified_16_reference']].reset_index();data(a,mid+'_disease_intervals');fig,ax=plt.subplots(figsize=(115/25.4,55/25.4));y=np.arange(3)
 ax.errorbar(a.difference,y,xerr=[a.difference-a.difference_low,a.difference_high-a.difference],fmt='o',ms=3,color='#0072B2',lw=.7,capsize=2);ax.axvline(.2,color='#D55E00',lw=.8,ls='--');ax.text(.205,.5,'Gate 0.20',color='#D55E00',fontsize=6,ha='left',va='center');ax.axvline(0,color='.7',lw=.5);ax.set(yticks=y,yticklabels=['Phase 2 native','Phase 3 original','Unified reference'],xlabel='Human-oriented disease score difference');save(fig,mid+'_unified_disease_effect',left=.31)
a=pd.read_csv(O/'01_group_identity/identity_effect_on_global_results.tsv',sep='\t');data(a,'identity_global_counts');fig,ax=plt.subplots(figsize=(110/25.4,70/25.4));cols=['high','partial','discordant','not_evaluable'];y=np.arange(4)
for i,(lab,c,m,off) in enumerate([('Original matrix','#0072B2','o',-.08),('Alternative mapping','#D55E00','D',.08)]):ax.scatter(a.iloc[i][cols].to_numpy(float),y+off,c=c,marker=m,s=18,label=lab)
ax.set(yticks=y,yticklabels=['High','Partial','Discordant','Not evaluable'],xlabel='Module–model comparisons',xlim=(0,42));ax.legend(fontsize=5.7);save(fig,'mapping_classification_comparison',left=.27)
(Q/'plot_export_metadata.json').write_text(json.dumps(exports,indent=2))
(O/'FIGURE_LEGENDS_中英文.md').write_text('''# Revision analysis figure legends / 第二轮统计图图注

Exact GSE249409 null / 精确枚举：All 252 fixed-size 5/5 label assignments are included, including the observed allocation. Every assignment refits filterByExpr/TMM/voom/limma and fgseaMultilevel with the original thresholds. The observed count of three High calls is met by two assignments. 每次重拟合使用全部10只独立动物，精确右尾P=2/252；不使用加一公式。

Joint null / 联合零假设：999 independently sampled joint assignments retain each dataset's group size and actual within-dataset gene dependence. The first model is sampled uniformly from its full label space; the other two are sampled from complete enumerations. Lines show the two observed classification counts under unresolved GSE236584 mappings. 三套无共享动物，但其中两套同研究来源；标签可交换性不等于实验室独立性。所有检验为返修新增探索分析。

High stability / 高保真稳定性：Five original High module–dataset comparisons are tested across 253 declared classification settings (243 threshold combinations, three alternative weighting schemes, six leave-one-component-out scores and one stricter Partial rule). The original setting is one of the threshold combinations. Settings retaining High are counts across design choices, not binomial probabilities, biological replicates or confidence intervals. 原分类的NES方向硬门槛、覆盖和其他明确门槛保留；未按显著性选择某个新规则。

Unified disease scores / 统一参考疾病效应：All eight control and eight vehicle animals are identical across stages. Points are human-oriented differences; bars are percentile 95% intervals from 2000 independent-animal stratified bootstrap resamples. Each panel compares native Phase-2 expression/reference, original Phase-3 expression with a 38-animal reference, and the same Phase-3 expression with one common 16-animal control/vehicle reference. The dashed line is the unchanged difference gate 0.20; absolute Hedges g≥0.50 is a separate gate reported in the table. 每模块使用完全相同冻结核心基因，未删除不利动物或调整门槛。

Mapping comparison / 分组映射对照：All 78 module–dataset comparisons remain visible in aggregate, including the 12 non-evaluable rows. Both mappings are sensitivity conditions; the alternative mapping is not presented as a confirmed correction. 原始与替代分组条件分别保留，不能用图文方向相合替代样本身份核验。

Implementation / 实现：Python Matplotlib with SciencePlots no-latex, Arial, original-vector PDF/SVG, actual 600dpi RGB LZW TIFF and PNG previews. Standalone statistical plots reuse the simple encodings from the first-round workflow; no new complex heatmap, composite layout or gallery preference is introduced. Figures are revision-analysis outputs, not author-approved final publication layouts.
''',encoding='utf-8')
