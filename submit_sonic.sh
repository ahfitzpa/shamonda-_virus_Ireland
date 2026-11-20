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
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p logs

module purge
module load snakemake/8.30.0
export SNAKEMAKE_CONDA_FRONTEND=conda
export XDG_CACHE_HOME=/scratch/fitzpatria/.cache
export PIP_CACHE_DIR=/scratch/fitzpatria/.cache/pip

source "$(dirname "$(which conda)")/../etc/profile.d/conda.sh"
conda deactivate 2>/dev/null || true

SNAKE_OPTS="--executor slurm --slurm-no-account --jobs 8 --cores 16 \
  --latency-wait 120 --use-conda --conda-prefix .snakemake/conda \
  --conda-frontend conda --rerun-incomplete --keep-going \
  --default-resources slurm_partition=shared runtime=120 mem_mb=0"

echo "[SLURM INFO] Running project_maureen phylogenetic & ICTV demarcation workflow"
snakemake -s Snakefile $SNAKE_OPTS
snakemake -s Snakefile --report report_project_maureen.html --jobs 1
