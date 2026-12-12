#!/usr/bin/env bash
set -euo pipefail

BASE="/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL"
INV09="/home/unbinder/projects/KANON_INV09_FULL_LIKELIHOOD"
OUT_LOG="$BASE/logs/HOURLY_STATUS_REPORT.log"
LATEST_TXT="/home/unbinder/KANON_HOURLY_STATUS.txt"

{
  echo "========================================================================"
  echo "KANON DAWN HOURLY STATUS REPORT | $(date -u -Is) (local $(date -Is))"
  echo "========================================================================"
  bash "$BASE/show_status.sh"
  echo ""
  echo "--- Active KANON Processes ---"
  ps -eo pid,pcpu,pmem,etime,args | grep -E 'kanon_mcmc_engine|run_all_4_ensembles|resume_kanon_dawn|live_monitor|run_inv09c' | grep -v grep || echo "(none)"
  echo ""
  echo "--- A03 / A04 Transactional Checkpoints ---"
  /home/unbinder/projects/shared_venv/bin/python - <<'PY'
import json, glob
for rid in ["P3-A03_KANON_80_20_calibrated_0p120000", "P3-A04_KANON_80_20_free_omegaDM"]:
    ckpts = sorted(glob.glob(f"/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL/chains/{rid}/{rid}.ckpt.*.json"))
    if not ckpts:
        print(f"  {rid}: no checkpoints yet")
    else:
        steps = [json.load(open(c))["committed_step"] for c in ckpts]
        print(f"  {rid}: committed_steps={steps} (total={sum(steps)})")
PY
  echo ""
  echo "--- INV09C Status ---"
  if [[ -f "$INV09/INV09C_DAWN_7DATASET_FULL_LIKELIHOOD.json" ]]; then
    /home/unbinder/projects/shared_venv/bin/python - <<'PY'
import json
d = json.load(open("/home/unbinder/projects/KANON_INV09_FULL_LIKELIHOOD/INV09C_DAWN_7DATASET_FULL_LIKELIHOOD.json"))
h = d["headline_comparison"]
print(f"  COMPLETE | VERDICT={d['verdict']['VERDICT_CODE']}")
print(f"  LCDM_6p(3NO) MAP={h['LCDM_6p_3genNO_MAP_chi2_data']:.4f} | M0 MAP={h['KANON_M0_Paper2_MAP_chi2_data']:.4f} | M1b_5p MAP={h['M1b_5p_FULL_OPT_MAP_chi2_data']:.4f} (dchi2={h['Delta_chi2_M1b_5p_vs_LCDM_MAP']:+.4f}, dAIC={h['Delta_AIC_M1b_5p_vs_LCDM_MAP_k5_vs_k6']:+.4f})")
PY
  elif [[ -f "$INV09/inv09c_dawn_7ds.log" ]]; then
    tail -n 5 "$INV09/inv09c_dawn_7ds.log"
  else
    echo "  (not started)"
  fi
  echo ""
} | tee "$LATEST_TXT" >> "$OUT_LOG"
