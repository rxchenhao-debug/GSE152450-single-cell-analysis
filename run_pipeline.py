#!/usr/bin/env python3
"""Run the complete GSE152450 workflow from the GEO processed matrix."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "analysis_results"
RESULTS.mkdir(exist_ok=True)

project_venv = (ROOT / ".venv").resolve()
active_prefix = Path(sys.prefix).resolve()
if active_prefix != project_venv:
    raise SystemExit(
        "This workflow requires the project-local .venv. Run run_pipeline.ps1, "
        "or invoke .venv\\Scripts\\python.exe run_pipeline.py."
    )

matrix = ROOT / "data" / "GSM4616047_scRNA-Seq_of_enriched_monocytes_matrix.txt.gz"
if not matrix.is_file():
    raise SystemExit(
        "Processed GEO matrix is missing. Download GSM4616047_scRNA-Seq_of_enriched_monocytes_matrix.txt.gz "
        "from the GSE152450 supplementary files and place it in data/."
    )

rscript = shutil.which("Rscript")
if not rscript:
    raise SystemExit("Rscript was not found on PATH. Install R and the packages listed in install_R_dependencies.R.")

env = os.environ.copy()
for key, value in {
    "MPLCONFIGDIR": str(RESULTS / "mplconfig"),
    "NUMBA_CACHE_DIR": str(RESULTS / "numba_cache"),
    "NUMBA_NUM_THREADS": "4",
    "OMP_NUM_THREADS": "4",
    "OPENBLAS_NUM_THREADS": "4",
    "MKL_NUM_THREADS": "4",
}.items():
    env[key] = value

def run_python(script: str) -> None:
    subprocess.run([sys.executable, str(ROOT / script)], cwd=ROOT, env=env, check=True)

def run_r(script: str) -> None:
    subprocess.run([rscript, str(ROOT / script)], cwd=ROOT, env=env, check=True)

run_python("run_gse152450_scanpy.py")
run_python("export_scdblfinder_input.py")
run_r("run_scdblfinder.R")
run_python("refine_gse152450_subclusters.py")
run_python("plot_umap_clusters_by_condition.py")
run_python("summarize_gse152450_subclusters.py")
run_r("run_gse152450_edgeR.R")
run_python("finalize_gse152450_report.py")
run_python("finalize_public_report.py")
print(f"Workflow completed. Results are in {RESULTS}")
