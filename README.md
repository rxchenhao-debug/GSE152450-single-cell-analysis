# GSE152450 单细胞 RNA-seq 重分析

本仓库提供 GSE152450 的 Scanpy、scDblFinder 与 edgeR 分析脚本、亚群分析、HTML 报告及样本级汇总结果。分析对象是 Kawasaki disease 与健康对照的富集单核细胞数据。

## 数据来源

- GEO accession GSE152450: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152450
- 论文 DOI 10.2147/JIR.S293993: https://doi.org/10.2147/JIR.S293993
- 处理后的表达矩阵需从 GEO supplementary files 单独下载。仓库不包含原始矩阵、FASTQ 或逐细胞表达对象。
- 样本标签到样本代号和组别的映射见 metadata/sample_manifest.csv。公开副本不包含 sample-tag 核苷酸序列。

## 分析设计和限制

共有四个生物学样本，健康对照 HI1、HI2 与 KD 样本 KD1、KD2，每组各两位供者。细胞不是独立生物学重复。组成汇总按样本计算，差异表达使用 sample × cell state 伪总体计数和 edgeR robust quasi-likelihood。每组样本量较小，因此差异结果仅作探索，需在独立队列复核。

本流程按样本运行 scDblFinder。由于没有 cell-loading 记录，无法以实际上样数量校准预期双细胞率。没有 TCR/BCR contig 文件，也没有原始液滴矩阵，因此不分析受体或环境 RNA。

## 目录

- run_pipeline.py：从 Scanpy 到报告整理的端到端入口
- run_gse152450_scanpy.py：质控、聚类、组成汇总、伪总体计数和 UMAP
- run_scdblfinder.R 与 export_scdblfinder_input.py：按样本双细胞检测
- refine_gse152450_subclusters.py、summarize_gse152450_subclusters.py：候选亚群分析
- run_gse152450_edgeR.R：伪总体差异表达
- analysis_results/GSE152450_analysis_report_zh.html：中文分析报告
- analysis_results/：可公开的图、汇总表和统计结果，不含逐细胞对象

## 运行

推荐使用 Python 3.10–3.12 和 R 4.3 或更新版本。项目将 Python 包安装到自己的 .venv，将 R 包安装到自己的 .Rlib。运行入口显式调用项目 Python，不依赖系统默认 python，也不修改 PyMOL 或其他项目的 Python 环境。先下载矩阵并放入 data/，文件名应为 GSM4616047_scRNA-Seq_of_enriched_monocytes_matrix.txt.gz。

    .\setup.ps1
    .\run_pipeline.ps1

setup.ps1 使用 Python Launcher 创建项目内的 .venv，安装 requirements.txt，并通过 install_R_dependencies.R 安装到项目内的 .Rlib。无需激活虚拟环境。run_pipeline.ps1 固定使用 .venv\Scripts\python.exe。Rscript 由已安装的 R 提供，分析依赖从 .Rlib 优先加载。

首次完整运行会生成 AnnData、逐细胞 QC/注释和 scDblFinder 输入中间文件。这些内容由 .gitignore 排除，不应提交。可公开汇总和报告保留在 analysis_results/。

## 主要结果

已纳入共享坐标的 Healthy/KD 聚类图、细分亚群图、QC 图、亚群注释汇总、伪总体 edgeR 结果和样本诊断。亚群名称属于基于 marker 的候选描述。每组只有两个供者，不应将供者偏倚或探索性差异直接解释为 KD 特异的细胞状态。

