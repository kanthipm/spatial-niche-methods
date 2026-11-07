#!/usr/bin/env bash
# SLURM job: run the whole benchmark grid (benchmark/grid.yaml) one cell at a time, then metrics + ranking.
# Submit from the repo root after scripts/cluster/setup.sh and the dataset prepare steps:
#   sbatch scripts/cluster/grid.sbatch                      # everything not yet finished
#   sbatch scripts/cluster/grid.sbatch --methods banksy     # extra args go to run_grid.py
# Resubmit after a time-out: finished cells are skipped.
#SBATCH --job-name=niche-grid
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/grid_%j.out
##SBATCH --partition=common
##SBATCH --gres=gpu:1
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source scripts/cluster/env.sh
command -v apptainer >/dev/null || module load apptainer 2>/dev/null || true
mkdir -p logs
PY=envs/stagate/bin/python
$PY benchmark/run_grid.py "$@" || echo "some grid cells failed (see benchmark/results/runs.csv)"
$PY benchmark/compute_metrics.py
"$RSCRIPT" benchmark/aggregate.R
