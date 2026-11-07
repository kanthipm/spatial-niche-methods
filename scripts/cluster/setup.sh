#!/usr/bin/env bash
# One-time setup on the cluster login node (needs internet). From the repo root:
#   bash scripts/cluster/setup.sh
# 1) uv + one Python venv per method (scripts/setup_python_envs.sh; CPU torch wheels, GPU optional)
# 2) R packages (BANKSY devel, BASS, SPARK, diceR, Seurat, SeuratWrappers) into $R_LIBS_USER via the container
set -euo pipefail
cd "$(dirname "$0")/../.."
source scripts/cluster/env.sh
command -v apptainer >/dev/null || module load apptainer 2>/dev/null || true
command -v uv >/dev/null || curl -LsSf https://astral.sh/uv/install.sh | sh
bash scripts/setup_python_envs.sh
"$RSCRIPT" scripts/setup_r.R
echo "setup done"
