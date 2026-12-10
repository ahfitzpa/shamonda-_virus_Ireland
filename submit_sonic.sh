#!/usr/bin/env bash
#SBATCH --job-name=shamonda_ireland
#SBATCH --output=logs/shamonda_ireland_%j.log
#SBATCH --error=logs/shamonda_ireland_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
## Optional SLURM email notifications (uncomment and set your address):
##SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=user@example.edu

# SLURM batch launcher for UCD Sonic HPC
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/Snakefile" ]]; then
  cd "$SLURM_SUBMIT_DIR"
else
  cd "$SCRIPT_DIR"
fi
mkdir -p logs

# Prevent login/base Python packages from shadowing Snakemake Conda environments
unset PYTHONPATH
module purge
module load snakemake/8.30.0
export SNAKEMAKE_CONDA_FRONTEND=conda

# Portable cache paths: honour existing XDG_CACHE_HOME, else writable scratch, else local workdir
if [[ -z "${XDG_CACHE_HOME:-}" ]]; then
  if [[ -n "${SCRATCH:-}" && -d "${SCRATCH}" && -w "${SCRATCH}" ]]; then
    export XDG_CACHE_HOME="${SCRATCH}/.cache"
  elif [[ -n "${USER:-}" && -d "/scratch/${USER}" && -w "/scratch/${USER}" ]]; then
    export XDG_CACHE_HOME="/scratch/${USER}/.cache"
  else
    export XDG_CACHE_HOME="${PWD}/.cache"
  fi
fi
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-${XDG_CACHE_HOME}/pip}"
mkdir -p "$XDG_CACHE_HOME" "$PIP_CACHE_DIR"

CONDA_BIN="$(command -v conda || true)"
if [[ -z "$CONDA_BIN" ]]; then
  echo "[SLURM ERROR] 'conda' not found on PATH after loading snakemake/8.30.0" >&2
  exit 1
fi
# shellcheck source=/dev/null
source "$(dirname "$CONDA_BIN")/../etc/profile.d/conda.sh"
while [[ "${CONDA_SHLVL:-0}" -gt 0 ]]; do
  conda deactivate || break
done

# Self-heal any partially created phylo conda env missing required Python modules
for envdir in .snakemake/conda/*_; do
  [[ -d "$envdir" ]] || continue
  if [[ -x "$envdir/bin/mafft" || -x "$envdir/bin/iqtree2" || -x "$envdir/bin/iqtree" ]]; then
    if ! "$envdir/bin/python3" -c "import Bio, yaml, pandas, matplotlib" 2>/dev/null; then
      echo "[SLURM WARN] Removing incomplete conda env: $envdir" >&2
      rm -rf "$envdir" "${envdir%_}.yaml" "${envdir%_}.env_setup_done"
    fi
  fi
done

# UCD Sonic's `shared` partition schedules on cores only and rejects SLURM `--mem`;
# `mem_mb=0` instructs snakemake-executor-plugin-slurm to omit `--mem`.
SNAKE_OPTS=(
  --executor slurm
  --slurm-no-account
  --jobs 8
  --cores 16
  --latency-wait 120
  --use-conda
  --conda-prefix .snakemake/conda
  --conda-frontend conda
  --rerun-incomplete
  --keep-going
  --default-resources slurm_partition=shared runtime=120 mem_mb=0
)

echo "[SLURM INFO] Running Shamonda virus Ireland 2026 phylogenetic & ICTV demarcation workflow"
snakemake -s Snakefile "${SNAKE_OPTS[@]}" "$@"

if [[ -f results/phylo/isolates_metadata.tsv ]]; then
  n_isolates=$(( $(wc -l < results/phylo/isolates_metadata.tsv) - 1 ))
  echo "[SLURM INFO] Isolates processed: ${n_isolates}"
fi

echo "[SLURM INFO] Workflow complete. Figures: figures/fig{1,2,3}_*.{png,eps}"
