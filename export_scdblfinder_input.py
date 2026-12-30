from pathlib import Path
import gzip
import shutil

import anndata as ad
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

OUT = Path(__file__).resolve().parent / "analysis_results"
adata = ad.read_h5ad(OUT / "GSE152450_qc_annotated.h5ad", backed="r")
counts = adata.layers["counts"]
if not sparse.issparse(counts):
    counts = sparse.csr_matrix(counts)
counts = counts.tocsr().astype("int32")
tmp = OUT / "scDblFinder_counts_genes_by_cells.mtx"
mmwrite(str(tmp), counts.T.tocoo())
with tmp.open("rb") as source, gzip.open(OUT / "scDblFinder_counts_genes_by_cells.mtx.gz", "wb") as target:
    shutil.copyfileobj(source, target)
tmp.unlink()
pd.Series(adata.var_names.astype(str)).to_csv(
    OUT / "scDblFinder_gene_names.txt", index=False, header=False
)
adata.obs[["sample_tag", "sample_id", "condition", "tag_status"]].to_csv(
    OUT / "scDblFinder_cell_metadata.csv", index_label="cell_index"
)
print(f"Exported {counts.shape[0]} QC-passed cells x {counts.shape[1]} genes")
