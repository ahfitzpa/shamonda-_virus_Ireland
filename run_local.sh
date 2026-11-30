#!/usr/bin/env bash
# Optional interactive / single-node runner (without SLURM executor)
set -euo pipefail

cd "$(dirname "$0")"
THREADS="${THREADS:-4}"
NJ_BOOT="${NJ_BOOT:-1000}"

python3 scripts/01_process_shamonda_drafts.py --config configs/shamonda_phylo.yaml --workdir .
python3 scripts/02_fetch_simbu_refs.py --config configs/shamonda_phylo.yaml --workdir .
python3 scripts/03_align_and_trim.py --config configs/shamonda_phylo.yaml --workdir . --threads "$THREADS"
python3 scripts/04_run_iqtree_and_summary.py --config configs/shamonda_phylo.yaml --workdir . --threads "$THREADS"
Rscript scripts/05_infer_nj_and_plot_ggtree.R . "$NJ_BOOT"
python3 scripts/06_plot_qc_and_diagnostics.py --workdir .
python3 scripts/08_advanced_eu2026_analyses.py --workdir .
python3 scripts/07_build_html_report.py --md report_shamonda_ucd.md --css report_style.css --out report_shamonda_ucd.html
