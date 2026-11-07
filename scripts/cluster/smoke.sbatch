#!/usr/bin/env bash
# SLURM job: prepare the public Xenium sample and smoke-test all nine methods on it, one after another.
# Submit from the repo root:   sbatch scripts/cluster/smoke.sbatch
# Adjust partition/account to your cluster (sinfo, sacctmgr show assoc user=$USER).
#SBATCH --job-name=niche-smoke
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/smoke_%j.out
##SBATCH --partition=common
##SBATCH --gres=gpu:1          # optional: the torch methods use CUDA if the env was built with GPU wheels
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source scripts/cluster/env.sh
command -v apptainer >/dev/null || module load apptainer 2>/dev/null || true
mkdir -p logs

if [ ! -f datasets/xenium_mouse_brain_10x/prepared/sample1/counts.mtx ]; then
  "$RSCRIPT" datasets/xenium_mouse_brain_10x/prepare.R
fi
if ! grep -q "cell_type" datasets/xenium_mouse_brain_10x/prepared/sample1/cells.csv; then
  "$RSCRIPT" banksy/run_banksy.R --config config/banksy_xenium_mouse_brain_celltypes.yaml
  "$RSCRIPT" datasets/xenium_mouse_brain_10x/add_cell_types.R
fi
bash scripts/run_smoke_tests.sh banksy nichecompass cellcharter stagate graphst bass cytocommunity scniche graphsage
