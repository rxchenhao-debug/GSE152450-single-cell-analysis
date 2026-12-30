from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent / "analysis_results"
adata = ad.read_h5ad(OUT / "GSE152450_qc_annotated.h5ad", backed="r")
obs = adata.obs.copy()
coords = np.asarray(adata.obsm["X_umap"])
conditions = ["Healthy", "KD"]
cluster_key = "leiden_r0_8"
clusters = sorted(obs[cluster_key].astype(str).unique(), key=lambda x: int(x))
palette = plt.get_cmap("tab10")
colors = {cluster: palette(i % 10) for i, cluster in enumerate(clusters)}

valid = obs["condition"].isin(conditions).to_numpy()
xy = coords[valid]
xspan = max(float(np.ptp(xy[:, 0])), 1.0)
yspan = max(float(np.ptp(xy[:, 1])), 1.0)
xlim = (float(xy[:, 0].min() - xspan * 0.04), float(xy[:, 0].max() + xspan * 0.04))
ylim = (float(xy[:, 1].min() - yspan * 0.04), float(xy[:, 1].max() + yspan * 0.04))

fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.5), sharex=True, sharey=True)
for ax, condition in zip(axes, conditions):
    condition_mask = obs["condition"].eq(condition).to_numpy()
    for cluster in clusters:
        mask = condition_mask & obs[cluster_key].astype(str).eq(cluster).to_numpy()
        ax.scatter(
            coords[mask, 0], coords[mask, 1],
            s=8, c=[colors[cluster]], alpha=0.78, linewidths=0, rasterized=True,
        )
    ax.set_title(f"{condition} (n={int(condition_mask.sum()):,} cells)")
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("UMAP 1")
    ax.grid(False)
axes[0].set_ylabel("UMAP 2")
handles = [
    plt.Line2D([0], [0], marker="o", linestyle="", color=colors[c],
               markersize=7, label=f"Cluster {c}")
    for c in clusters
]
fig.legend(handles=handles, loc="lower center", ncol=len(clusters),
           frameon=False, bbox_to_anchor=(0.5, 0.01))
fig.suptitle("Leiden clusters by condition on the shared UMAP embedding", y=0.99)
fig.tight_layout(rect=(0, 0.10, 1, 0.95))
fig.savefig(OUT / "umap_clusters_by_condition_shared_axes.png", dpi=220, bbox_inches="tight")
fig.savefig(OUT / "umap_clusters_by_condition_shared_axes.pdf", bbox_inches="tight")
plt.close(fig)

report_path = OUT / "GSE152450_analysis_report_zh.html"
report = report_path.read_text(encoding="utf-8")
anchor = "<h2>细胞注释和标志基因</h2>"
section = (
    '<h3>健康对照与 KD 的聚类对照图</h3>'
    '<p>左右面板使用同一批 QC 通过细胞计算得到的共同 UMAP 坐标，'
    '仅按 Healthy 与 KD 拆分显示。两面板共享坐标范围、比例和 Leiden r=0.8 簇颜色，'
    '因此可直接对照簇的位置。这里没有在两组内分别重算 UMAP 或聚类。</p>'
    '<img src="umap_clusters_by_condition_shared_axes.png" '
    'alt="Healthy and KD Leiden clusters on shared UMAP axes">'
)
if anchor in report and "umap_clusters_by_condition_shared_axes.png" not in report:
    report_path.write_text(report.replace(anchor, section + anchor, 1), encoding="utf-8")
print(f"Wrote shared-axis condition UMAP to {OUT}")
