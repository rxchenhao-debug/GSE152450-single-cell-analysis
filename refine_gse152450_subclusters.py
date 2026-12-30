from pathlib import Path

import anndata as ad
import igraph as ig
import random
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

OUT = Path(__file__).resolve().parent / "analysis_results"
adata = ad.read_h5ad(OUT / "GSE152450_qc_annotated.h5ad")
parents = ["Classical-like (CM)", "Intermediate-like (IM)", "Lymphoid-like (T/NK)"]
resolutions = [0.4, 0.6, 0.8, 1.0, 1.2]
selected_resolution = 0.8
seed = 17
conn_all = adata.obsp["connectivities"].tocsr()
coords_all = np.asarray(adata.obsm["X_umap"])
X = adata.raw.X.tocsr() if sparse.issparse(adata.raw.X) else sparse.csr_matrix(adata.raw.X)
genes = np.asarray(adata.raw.var_names.astype(str))

summary_rows = []
cell_rows = []
marker_rows = []
parent_results = {}
for parent in parents:
    mask = adata.obs["cell_state"].astype(str).eq(parent).to_numpy()
    global_indices = np.flatnonzero(mask)
    conn = conn_all[mask][:, mask].tocoo()
    upper = sparse.triu(sparse.csr_matrix(conn), k=1).tocoo()
    graph = ig.Graph(n=len(global_indices), edges=list(zip(upper.row.tolist(), upper.col.tolist())), directed=False)
    graph.es["weight"] = upper.data.astype(float).tolist()
    print(f"Subclustering {parent}: {len(global_indices)} cells, {graph.ecount()} edges", flush=True)
    partitions = {}
    for resolution in resolutions:
        ig.set_random_number_generator(random.Random(seed + int(resolution * 10)))
        part = graph.community_leiden(
            objective_function="modularity", weights="weight",
            resolution=resolution, n_iterations=2,
        )
        labels = np.asarray(part.membership, dtype=int)
        partitions[resolution] = labels
        values, counts = np.unique(labels, return_counts=True)
        summary_rows.append({
            "parent_state": parent, "resolution": resolution,
            "n_cells": len(global_indices), "n_subclusters": len(values),
            "min_cluster_cells": int(counts.min()),
            "clusters_under_1pct": int((counts < 0.01 * len(global_indices)).sum()),
            "cluster_sizes": "; ".join(f"{v}:{c}" for v, c in zip(values, counts)),
        })
        print(f"  resolution {resolution}: {len(values)} groups; min={counts.min()}", flush=True)
    labels = partitions[selected_resolution]
    parent_results[parent] = (global_indices, labels)
    for gi, label in zip(global_indices, labels):
        row = adata.obs.iloc[gi]
        cell_rows.append({
            "cell_index": adata.obs_names[gi], "sample_id": str(row["sample_id"]),
            "condition": str(row["condition"]), "parent_state": parent,
            "fine_subcluster": int(label),
        })
    # Descriptive markers on the log-normalized raw layer, without cell-level p-values.
    parent_X = X[global_indices]
    for label in sorted(np.unique(labels)):
        inside = np.flatnonzero(labels == label)
        outside = np.flatnonzero(labels != label)
        if len(inside) < 10 or len(outside) < 10:
            continue
        xin = parent_X[inside]
        xout = parent_X[outside]
        mean_in = np.asarray(xin.mean(axis=0)).ravel()
        mean_out = np.asarray(xout.mean(axis=0)).ravel()
        pct_in = np.asarray((xin > 0).mean(axis=0)).ravel()
        pct_out = np.asarray((xout > 0).mean(axis=0)).ravel()
        effect = mean_in - mean_out
        eligible = (pct_in >= 0.15) & (effect > 0)
        idx = np.flatnonzero(eligible)
        top = idx[np.argsort(effect[idx])[-30:][::-1]]
        for rank, j in enumerate(top, start=1):
            marker_rows.append({
                "parent_state": parent, "fine_subcluster": int(label), "rank": rank,
                "gene": genes[j], "mean_log_expression_in": float(mean_in[j]),
                "mean_log_expression_out": float(mean_out[j]),
                "mean_log_expression_difference": float(effect[j]),
                "pct_cells_in": float(pct_in[j] * 100),
                "pct_cells_out": float(pct_out[j] * 100),
            })

pd.DataFrame(summary_rows).to_csv(OUT / "subcluster_resolution_sensitivity.csv", index=False)
cells = pd.DataFrame(cell_rows)
cells.to_csv(OUT / "cell_subcluster_annotations.csv", index=False)
pd.DataFrame(marker_rows).to_csv(OUT / "subcluster_top_markers.csv", index=False)
composition = (
    cells.groupby(["parent_state", "fine_subcluster", "sample_id", "condition"], observed=True)
    .size().rename("cells").reset_index()
)
composition["sample_fraction_pct"] = composition["cells"] / composition.groupby(
    ["parent_state", "sample_id"], observed=True
)["cells"].transform("sum") * 100
composition.to_csv(OUT / "subcluster_composition_by_sample.csv", index=False)

# Map state-specific labels back onto the original shared UMAP coordinates.
all_xy = coords_all
xspan = max(float(np.ptp(all_xy[:, 0])), 1.0)
yspan = max(float(np.ptp(all_xy[:, 1])), 1.0)
xlim = (float(all_xy[:, 0].min() - xspan * .04), float(all_xy[:, 0].max() + xspan * .04))
ylim = (float(all_xy[:, 1].min() - yspan * .04), float(all_xy[:, 1].max() + yspan * .04))
fig, axes = plt.subplots(3, 2, figsize=(13, 15), sharex=True, sharey=True)
for row_i, parent in enumerate(parents):
    global_indices, labels = parent_results[parent]
    label_values = sorted(np.unique(labels).tolist())
    palette = plt.get_cmap("tab10")
    colors = {lab: palette(i % 10) for i, lab in enumerate(label_values)}
    xy = all_xy[global_indices]
    conditions = adata.obs.iloc[global_indices]["condition"].to_numpy()
    for col_i, condition in enumerate(["Healthy", "KD"]):
        ax = axes[row_i, col_i]
        cond_mask = conditions == condition
        for label in label_values:
            m = cond_mask & (labels == label)
            ax.scatter(xy[m, 0], xy[m, 1], s=8, c=[colors[label]], alpha=.78,
                       linewidths=0, rasterized=True)
        ax.set_title(f"{parent} | {condition} (n={int(cond_mask.sum())})")
        ax.set_xlim(xlim); ax.set_ylim(ylim); ax.set_aspect("equal", adjustable="box")
        if row_i == 2: ax.set_xlabel("UMAP 1")
        if col_i == 0: ax.set_ylabel("UMAP 2")
        handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=colors[lab],
                              markersize=6, label=f"subcluster {lab}") for lab in label_values]
        if handles:
            ax.legend(handles=handles, loc="best", frameon=False, fontsize=8)
fig.suptitle("State-specific Leiden subclusters on the shared UMAP embedding (r=0.8)", y=.995)
fig.tight_layout(rect=(0, 0, 1, .985))
fig.savefig(OUT / "umap_fine_subclusters_by_condition.png", dpi=200, bbox_inches="tight")
fig.savefig(OUT / "umap_fine_subclusters_by_condition.pdf", bbox_inches="tight")
plt.close(fig)

report_path = OUT / "GSE152450_analysis_report_zh.html"
report = report_path.read_text(encoding="utf-8")
anchor = "<h2>细胞注释和标志基因</h2>"
section = (
    '<h3>主要细胞状态内的细分亚群</h3>'
    '<p>在 CM-like、IM-like 和 T/NK-like 母群内分别对原邻接图诱导子图做 Leiden r=0.8 细分，'
    '再映射回原共同 UMAP 坐标并按 Healthy/KD 分面。marker 表依据归一化表达的均值差和表达细胞比例排序，'
    '仅作描述，不报告单细胞显著性检验。分辨率敏感性、每供者亚群比例见配套 CSV，亚群命名需结合 marker 和独立验证。</p>'
    '<img src="umap_fine_subclusters_by_condition.png" alt="Fine subclusters by state and condition on shared UMAP">'
)
if anchor in report and "umap_fine_subclusters_by_condition.png" not in report:
    report_path.write_text(report.replace(anchor, section + anchor, 1), encoding="utf-8")
print("Wrote fine subcluster tables and figure", flush=True)
