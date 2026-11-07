#!/usr/bin/env bash
# Linux equivalent of run_smoke_tests.ps1: runs the given methods ONE AT A TIME on the Xenium sample, logs to
# outputs/smoke_logs/, then checks every output folder against the contract. From the repo root:
#   bash scripts/run_smoke_tests.sh [stagate graphst bass cytocommunity scniche graphsage ...]
# Uses $RSCRIPT if set (e.g. the cluster container wrapper), else Rscript on PATH.
cd "$(dirname "$0")/.."
RS="${RSCRIPT:-Rscript}"
METHODS=("$@"); [ ${#METHODS[@]} -eq 0 ] && METHODS=(stagate graphst bass cytocommunity scniche graphsage)
mkdir -p outputs/smoke_logs
for m in "${METHODS[@]}"; do
  log="outputs/smoke_logs/$m.log"
  echo "=== $m  $(date +%H:%M:%S)  log: $log"
  "$RS" "$m/run_$m.R" --config "config/${m}_xenium_mouse_brain.yaml" > "$log" 2>&1
  echo "=== $m exit code $?"; tail -n 3 "$log"
done
PY=$(ls envs/graphcompass/bin/python envs/stagate/bin/python 2>/dev/null | head -1)
"${PY:-python3}" scripts/check_outputs.py --all
