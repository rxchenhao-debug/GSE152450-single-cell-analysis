#!/usr/bin/env python3
"""Keep the HTML report consistent with the public repository contents."""
from pathlib import Path
import re

report_path = Path(__file__).resolve().parent / "analysis_results" / "GSE152450_analysis_report_zh.html"
html = report_path.read_text(encoding="utf-8")
html = re.sub(
    r'<div class="note">.*?</div>',
    '<div class="note">对主要 QC 通过细胞按样本运行 scDblFinder，doublet 率由算法估计。'
    '没有 cell-loading 信息，无法用实际上样数量校准预期 doublet 率。预测结果用于候选标记和敏感性检查，不等于实验确认。</div>',
    html,
    count=1,
    flags=re.DOTALL,
)
html = html.replace(
    "<li>没有 scDblFinder/Scrublet，doublet 结果限于供应商 Multiplet call 和高计数离群复核。</li>",
    '<li>scDblFinder 对主要 QC 通过细胞按样本运行，汇总见 <code>scDblFinder_summary_by_sample.csv</code>。'
    '没有 cell-loading 信息用于校准 doublet 率。</li>',
)
public_outputs = (
    '<h2>主要输出</h2><ul>'
    '<li>本仓库包含可复现脚本、HTML 报告、图片和样本级/亚群级汇总。</li>'
    '<li>伪总体差异分析结果与 edgeR 诊断文件见 edgeR_*.csv。</li>'
    '<li>主要聚类、组成、QC 和亚群汇总见对应 CSV 文件。</li>'
    '<li>原始矩阵、逐细胞表格和大型 AnnData 对象因体积及逐细胞内容未放入仓库，可从 GEO 下载矩阵后重新运行。</li>'
    '</ul>'
)
html, count = re.subn(r"<h2>主要输出</h2>.*?(?=<p>GEO )", public_outputs, html, count=1, flags=re.DOTALL)
if count != 1:
    raise RuntimeError("Could not find the report's output section to update")
report_path.write_text(html, encoding="utf-8")
