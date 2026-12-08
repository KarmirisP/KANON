#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON="${PYTHON:-python3}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

echo "=== KANON Portable Reproducibility Suite ==="
echo "Repository root: ${ROOT}"
echo "Python binary:   ${PYTHON}"

echo ""
echo "[1/4] Tier 1: Archive Authentication, Manuscript Binding & Security Audit"
"${PYTHON}" -u "${ROOT}/reproduce/01_verify_archives_and_manuscripts.py"

echo ""
echo "[2/4] Tier 2: Paper I (Rev. 1) Symbolic & Analytical Recomputation"
"${PYTHON}" -u "${ROOT}/reproduce/02_recompute_paper1_symbolic.py"

echo ""
echo "[3/4] Tier 3: Paper II (Rev. 2) Microscopic Numerical Recomputation"
"${PYTHON}" -u "${ROOT}/reproduce/03_recompute_paper2_microscopic.py"

echo ""
echo "[4/4] Tier 4: Cosmological Likelihood Environment Check"
if [[ "${1:-}" == "--with-cosmology" ]]; then
  "${PYTHON}" -u "${ROOT}/reproduce/04_reproduce_cosmology_likelihood.py" --eval-bestfit
else
  "${PYTHON}" -u "${ROOT}/reproduce/04_reproduce_cosmology_likelihood.py" --check-only
fi

echo ""
echo "=== ALL EXECUTED REPRODUCIBILITY TIERS PASSED ==="
