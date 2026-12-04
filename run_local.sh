#!/usr/bin/env bash
# Single-node local runner (executes the active workflow without SLURM)
set -euo pipefail

cd "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THREADS="${THREADS:-4}"

if ! command -v snakemake >/dev/null 2>&1; then
  echo "[ERROR] 'snakemake' not found on PATH. Load Snakemake or activate its Conda environment first." >&2
  exit 1
fi

SNAKE_OPTS=(
  -s Snakefile
  --cores "$THREADS"
  --use-conda
  --conda-prefix .snakemake/conda
  --rerun-incomplete
)

snakemake "${SNAKE_OPTS[@]}" "$@"
