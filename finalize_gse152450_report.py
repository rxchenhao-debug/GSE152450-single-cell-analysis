#!/usr/bin/env python3
"""Append edgeR results and sample-level diagnostics to the Scanpy HTML report."""
from pathlib import Path
import shutil
import pandas as pd

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'analysis_results'
report_path=OUT/'GSE152450_analysis_report_zh.html'
de=pd.read_csv(OUT/'edgeR_pseudobulk_DE_by_state.csv')
status=pd.read_csv(OUT/'edgeR_status_by_state.csv')
corr=pd.read_csv(OUT/'edgeR_sample_correlations.csv')
diag=pd.read_csv(OUT/'edgeR_sample_diagnostics.csv')

summary=[]
for _,row in status.iterrows():
    d=de[de.state==row.state]
    hits=int((d.FDR<0.05).sum()) if len(d) else 0
    top=', '.join(f"{r.gene} ({r.logFC:+.2f}, FDR {r.FDR:.3g})" for r in d.sort_values('FDR').head(5).itertuples())
    summary.append({'state':row.state,'status':row.status,'genes_tested':getattr(row,'genes_tested',0),
                    'FDR_lt_0.05':hits,'leading_genes_logFC_FDR':top})
summary_df=pd.DataFrame(summary)
summary_df.to_csv(OUT/'edgeR_summary_by_state.csv',index=False)
summary_html=summary_df.to_html(index=False,border=0,classes='data',escape=True)

top_df=(de.sort_values(['state','FDR','PValue']).groupby('state',as_index=False,group_keys=False).head(10)
        [['state','gene','logFC','logCPM','PValue','FDR','n_HI','n_KD','min_cells_per_profile']])
top_df.to_csv(OUT/'edgeR_top_genes_by_state.csv',index=False)
top_html=top_df.round({'logFC':3,'logCPM':2,'PValue':5,'FDR':5}).to_html(index=False,border=0,classes='data')

corr_html=corr.round(3).to_html(index=False,border=0,classes='data')
diag_html=diag.round(0).to_html(index=False,border=0,classes='data')
images=''.join(f'<h3>{state}</h3><img src="edgeR_MDS_{slug}.png" alt="edgeR MDS {state}">' for state,slug in [
    ('Classical-like (CM)','Classical_like_CM_'),('Intermediate-like (IM)','Intermediate_like_IM_'),('Lymphoid-like (T/NK)','Lymphoid_like_T_NK_')]
    if (OUT/f'edgeR_MDS_{slug}.png').exists())

candidate=de[(de.state=='Classical-like (CM)') & de.gene.isin(['S100A12','FOLR3','IL1R2','MT.TN'])]
candidate_html=candidate[['gene','logFC','PValue','FDR']].round(5).to_html(index=False,border=0,classes='data')
section=f'''<h2>edgeR 伪总体结果</h2>
<p>edgeR robust quasi-likelihood 结果按细胞状态分别做 FDR 调整。每组只有两个供者，FDR 命中需谨慎看待，且不能替代独立样本验证。</p>
{summary_html}<h3>每个状态的前 10 个基因</h3>{top_html}
<h3>论文关注的 CM 标志</h3><p>这些候选基因的效应量与 FDR 单独列出，避免根据方向或单个供者就下结论。</p>{candidate_html}
<h2>伪总体样本诊断</h2><p>以下 MDS 和相关性诊断基于每个样本、每种细胞状态的 TMM 归一化计数。若同组供者间相似度低，疾病组结果可能受到供者差异影响。</p>{corr_html}{diag_html}{images}
'''
text=report_path.read_text(encoding='utf-8')
anchor='<h2>工作流程限制和缺失输入</h2>'
if anchor in text:
    text=text.replace(anchor,section+anchor,1)
else:
    raise RuntimeError('Report insertion anchor not found')
text=text.replace('<li><code>run_gse152450_scanpy.py</code> 和 <code>run_gse152450_edgeR.R</code>：分析脚本</li>',
                  '<li><code>run_gse152450_pipeline.py</code>、<code>run_gse152450_scanpy.py</code> 和 <code>run_gse152450_edgeR.R</code>：可复现流程脚本</li>')
text=text.replace('<li><code>edgeR_pseudobulk_DE_by_state.csv</code>：edgeR 差异结果</li>',
                  '<li><code>edgeR_pseudobulk_DE_by_state.csv</code>、<code>edgeR_summary_by_state.csv</code> 和 <code>edgeR_top_genes_by_state.csv</code>：edgeR 结果与摘要</li>')
text=text.replace('<li><code>software_versions.json</code>：软件版本</li>',
                  '<li><code>edgeR_sample_correlations.csv</code>、<code>edgeR_sample_diagnostics.csv</code> 和 edgeR_MDS 图：样本诊断</li><li><code>software_versions.json</code>：软件版本</li>')
report_path.write_text(text,encoding='utf-8')
shutil.copy2(Path(__file__),OUT/'finalize_gse152450_report.py')
print('Final report updated with edgeR tables, diagnostics and MDS plots.')
