#!/bin/bash
#SBATCH --job-name=project_maureen
#SBATCH --output=logs/project_maureen_%j.log
#SBATCH --error=logs/project_maureen_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=amy.fitzpatrick@ucd.ie

# SLURM scheduler job for UCD Sonic HPC (modelled on conifer_pest_virome/phase3/submit_phase3.sh)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p logs

# Clean environment hygiene so login/base Python never shadows Snakemake conda envs
unset PYTHONPATH || true
module purge
module load snakemake/8.30.0
export SNAKEMAKE_CONDA_FRONTEND=conda
export XDG_CACHE_HOME=/scratch/fitzpatria/.cache
export PIP_CACHE_DIR=/scratch/fitzpatria/.cache/pip

source "$(dirname "$(which conda)")/../etc/profile.d/conda.sh"
while [[ "${CONDA_SHLVL:-0}" -gt 0 ]]; do
  conda deactivate 2>/dev/null || break
done

# Self-heal any partially created phylo conda env (missing Bio/yaml/matplotlib)
for envdir in .snakemake/conda/*_; do
  [[ -d "$envdir" ]] || continue
  if [[ -x "$envdir/bin/mafft" || -x "$envdir/bin/iqtree2" || -x "$envdir/bin/iqtree" ]]; then
    if ! "$envdir/bin/python3" -c "import Bio, yaml, pandas, matplotlib" 2>/dev/null; then
      echo "[SLURM WARN] Removing incomplete conda env: $envdir"
      rm -rf "$envdir" "${envdir%_}.yaml" "${envdir%_}.env_setup_done" 2>/dev/null || true
    fi
  fi
done

SNAKE_OPTS="--executor slurm --slurm-no-account --jobs 8 --cores 16 \
  --latency-wait 120 --use-conda --conda-prefix .snakemake/conda \
  --conda-frontend conda --rerun-incomplete --keep-going \
  --default-resources slurm_partition=shared runtime=120 mem_mb=0"

echo "[SLURM INFO] Running project_maureen phylogenetic & ICTV demarcation workflow (2026 SHAV-EU1/EU2)"
snakemake -s Snakefile $SNAKE_OPTS

if [[ -f results/phylo/isolates_metadata.tsv ]]; then
  echo "[SLURM INFO] Isolates processed (incl. header): $(wc -l < results/phylo/isolates_metadata.tsv)"
fi

snakemake -s Snakefile --report report_project_maureen.html --jobs 1
echo "[SLURM INFO] Workflow complete. Reports: report_shamonda_ucd.html & report_project_maureen.html"
