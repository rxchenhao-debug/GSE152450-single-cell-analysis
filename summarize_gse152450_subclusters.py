from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent / "analysis_results"
manual = {
    ("Classical-like (CM)", 0): ("炎症/趋化因子高表达型", "CCL3, IL1B, CCL4, TNFAIP3, HLA-DRB1/DRB5"),
    ("Classical-like (CM)", 1): ("S100A8/A9/A12 与 FOLR3 高表达型", "S100A8, S100A9, S100A12, FOLR3, CLU"),
    ("Classical-like (CM)", 2): ("CLEC12A/MNDA 型，供者或性别相关信号待核实", "CLEC12A, MNDA, CPVL, XIST, LILRB1"),
    ("Classical-like (CM)", 3): ("THBS1/HSPA5 激活或应激相关型", "THBS1, HSPA5, FOLR3, S100A12, ACSL1"),
    ("Intermediate-like (IM)", 0): ("GPR183/CLEC10A/HLA-DQ 高表达型", "GPR183, RGS1, CLEC10A, HLA-DQA1, FCER1A"),
    ("Intermediate-like (IM)", 1): ("FCGR3A/CDKN1C/MS4A7 单核细胞样", "FCGR3A, CDKN1C, MS4A7, C5AR1, TCF7L2"),
    ("Intermediate-like (IM)", 2): ("FCGR3A/EGR1/TNF 应答相关型", "FCGR3A, C5AR1, EGR1, TNF, LILRB2"),
    ("Intermediate-like (IM)", 3): ("CCL3/CCL4/IL1B 炎症型", "CCL3, CCL4, IL1B, TNF, NFKBIZ"),
    ("Intermediate-like (IM)", 4): ("FCN1/HBEGF/IL1B 活化单核细胞样", "FCN1, HBEGF, IL1B, DUSP6, MS4A6A"),
    ("Intermediate-like (IM)", 5): ("B 系标志阳性，疑似混入或混合条码", "MS4A1, CD79A, IGHM, IGKC, CD69"),
    ("Lymphoid-like (T/NK)", 0): ("IL7R/TCF7/LEF1 T 细胞样", "IL7R, TCF7, LEF1, FYB1, TRBC2"),
    ("Lymphoid-like (T/NK)", 1): ("细胞毒性 NK/T 样", "NKG7, GNLY, CCL5, FGFBP2, PRF1"),
    ("Lymphoid-like (T/NK)", 2): ("标志较弱的未定淋巴样亚群", "TAGLN2, LIMS1, VIM, ENO1, SERPINB1"),
}
cells = pd.read_csv(OUT / "cell_subcluster_annotations.csv")
comp = pd.read_csv(OUT / "subcluster_composition_by_sample.csv")
rows = []
for (parent, cluster), group in cells.groupby(["parent_state", "fine_subcluster"], sort=False):
    annotation, markers = manual[(parent, int(cluster))]
    row = {
        "parent_state": parent, "fine_subcluster": int(cluster), "cells": len(group),
        "provisional_label_zh": annotation, "leading_descriptive_markers": markers,
    }
    for sid in ["HI1", "HI2", "KD1", "KD2"]:
        val = comp[(comp.parent_state == parent) & (comp.fine_subcluster == cluster) & (comp.sample_id == sid)]
        row[f"{sid}_fraction_pct"] = float(val.sample_fraction_pct.iloc[0]) if len(val) else 0.0
    rows.append(row)
summary = pd.DataFrame(rows)
summary.to_csv(OUT / "subcluster_annotation_summary.csv", index=False)

report_path = OUT / "GSE152450_analysis_report_zh.html"
report = report_path.read_text(encoding="utf-8")
start = "<h3>主要细胞状态内的细分亚群</h3>"
end = "<h2>细胞注释和标志基因</h2>"
table = summary.rename(columns={
    "parent_state": "母群", "fine_subcluster": "亚群", "cells": "细胞数",
    "provisional_label_zh": "暂定描述", "leading_descriptive_markers": "代表性标志",
    "HI1_fraction_pct": "HI1比例%", "HI2_fraction_pct": "HI2比例%",
    "KD1_fraction_pct": "KD1比例%", "KD2_fraction_pct": "KD2比例%",
}).round(1).to_html(index=False, border=0, classes="data")
section = (
    '<h3>主要细胞状态内的细分亚群</h3>'
    '<p>在 CM-like、IM-like 和 T/NK-like 母群内分别对原邻接图诱导子图做 Leiden r=0.8 细分，'
    '再映射回原共同 UMAP 坐标并按 Healthy/KD 分面。表中亚群描述依据归一化表达均值差和表达细胞比例，'
    '属于候选注释，没有进行单细胞显著性检验。CM 亚群在 HI1/HI2 与 KD1/KD2 间呈现明显供者偏倚；'
    'IM 亚群 5 有 B 系标志，建议视为可疑混入/混合条码并做敏感性检查。每组仅两位供者，不能据此把亚群解释成疾病特异状态。</p>'
    + table
    + '<img src="umap_fine_subclusters_by_condition.png" alt="Fine subclusters by state and condition on shared UMAP">'
)
if start in report and end in report:
    i, j = report.index(start), report.index(end)
    report = report[:i] + section + report[j:]
    # Add the new result files to the report's output index.
    marker = '<li><code>software_versions.json</code>：软件版本</li>'
    extra = (
        '<li><code>subcluster_annotation_summary.csv</code>、<code>subcluster_top_markers.csv</code>：亚群候选注释与描述性 marker</li>'
        '<li><code>subcluster_resolution_sensitivity.csv</code>、<code>subcluster_composition_by_sample.csv</code>：分辨率与供者组成</li>'
        '<li><code>refine_gse152450_subclusters.py</code>：可复现的亚群细分脚本</li>'
    )
    if marker in report and "subcluster_annotation_summary.csv" not in report:
        report = report.replace(marker, extra + marker, 1)
    report_path.write_text(report, encoding="utf-8")
print("Wrote provisional subcluster summary and updated report", flush=True)
