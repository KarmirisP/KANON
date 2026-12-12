#!/usr/bin/env bash
set -euo pipefail
BASE="/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL"
PY="/home/unbinder/projects/shared_venv/bin/python"
ENGINE="$BASE/source/kanon_mcmc_engine.py"
VALIDATOR="$BASE/source/validate_ensemble_convergence.py"

export OMP_NUM_THREADS=3
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2
export PYTHONNOUSERSITE=1
export PYTHONUNBUFFERED=1
export MPLCONFIGDIR=/tmp/mpl_kanon
ulimit -c 0 || true

# Gate MCMC-R5 Configuration-Aware Convergence Gate:
# Delegates to validate_ensemble_convergence.py, which reads exact stopping
# thresholds from configs/<RID>.yaml (never silently relaxing A02/A03/A04
# target_Rminus1=0.005, while preserving A01's documented original Gate 8 record).
verify_authenticated_convergence() {
  local rid="$1"
  local cfg_file="$BASE/configs/${rid}.yaml"
  local conv_file="$BASE/chains/${rid}/${rid}.convergence.json"
  local chain_dir="$BASE/chains/${rid}"
  "$PY" "$VALIDATOR" "$cfg_file" "$conv_file" "$chain_dir" "$rid"
}

ENSEMBLES=(
  "P3-A01_LCDM_6p"
  "P3-A02_KANON_80_20_matched_0p118985"
  "P3-A03_KANON_80_20_calibrated_0p120000"
  "P3-A04_KANON_80_20_free_omegaDM"
)

for RID in "${ENSEMBLES[@]}"; do
  if verify_authenticated_convergence "$RID"; then
    echo "[QUEUE] $RID authenticated converged, skipping."
    continue
  fi
  echo "=================================================================="
  echo "[QUEUE] Launching/Resuming 4-chain MPI production MCMC: $RID ($(date -u -Is))"
  echo "=================================================================="
  /usr/bin/mpirun --oversubscribe -n 4 "$PY" "$ENGINE" "$BASE/configs/${RID}.yaml" --resume --max-steps 5000 2>&1 | tee -a "$BASE/logs/${RID}.log"
  if ! verify_authenticated_convergence "$RID"; then
    echo "[QUEUE ERROR] $RID exited without passing YAML-configured convergence gates! Halting queue." >&2
    exit 2
  fi
  echo "[QUEUE] Finished & Authenticated $RID ($(date -u -Is))"
done

echo "[QUEUE] ALL FOUR AUTHORIZED PRODUCTION ENSEMBLES AUTHENTICATED CONVERGED ($(date -u -Is))!"
