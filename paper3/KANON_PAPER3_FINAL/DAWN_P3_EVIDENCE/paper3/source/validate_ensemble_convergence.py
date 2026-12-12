#!/usr/bin/env python3
"""
Gate MCMC-R5 Configuration-Aware Convergence Validator.

Reads exact stopping thresholds and parameter schema from configs/<RID>.yaml:
  - target_Rminus1  (0.005 for A02, A03, A04 — NEVER silently relaxed!)
  - target_rhat     (1.008)
  - target_bulk_ess (1200.0)
  - target_tail_ess (500.0)

Preserves A01's established convergence under its original documented Gate 8
criteria (R-1 < 0.01, Rhat < 1.01, Bulk ESS >= 1000, Tail ESS >= 400) while
explicitly flagging that policy distinction for harmonized publication reporting.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import yaml

# Original documented Gate 8 mandatory standard (preserved explicitly ONLY for legacy A01)
A01_ORIGINAL_GATE8_THRESHOLDS = {
    "target_Rminus1": 0.01,
    "target_rhat": 1.01,
    "target_bulk_ess": 1000.0,
    "target_tail_ess": 400.0,
}


def validate_ensemble_convergence(
    cfg_path: Path,
    conv_path: Path,
    chain_dir: Path,
    expected_rid: str,
    *,
    allow_preserved_a01: bool = True,
) -> dict[str, Any]:
    errors: list[str] = []

    if not cfg_path.exists():
        return {"passed": False, "run_id": expected_rid, "errors": [f"missing config YAML: {cfg_path}"]}

    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    cfg_rid = cfg.get("run_id")
    if cfg_rid != expected_rid:
        errors.append(f"YAML run_id mismatch: {cfg_rid} != {expected_rid}")

    mcmc_opts = cfg.get("mcmc_options", {})
    cosmo_params = list(mcmc_opts.get("cosmo_params", []))
    nuis_params = list(mcmc_opts.get("nuis_params", []))
    expected_sampled = cosmo_params + nuis_params

    yaml_thresholds = {
        "target_Rminus1": float(mcmc_opts["target_Rminus1"]),
        "target_rhat": float(mcmc_opts["target_rhat"]),
        "target_bulk_ess": float(mcmc_opts["target_bulk_ess"]),
        "target_tail_ess": float(mcmc_opts["target_tail_ess"]),
    }
    cfg_sha256 = hashlib.sha256(cfg_path.read_bytes()).hexdigest()

    if not conv_path.exists():
        return {
            "passed": False,
            "run_id": expected_rid,
            "yaml_thresholds": yaml_thresholds,
            "config_sha256": cfg_sha256,
            "errors": ["missing convergence JSON"],
        }

    try:
        doc = json.loads(conv_path.read_text(encoding="utf-8"))
        if not isinstance(doc, dict):
            raise ValueError("root is not JSON object")
    except Exception as exc:
        return {
            "passed": False,
            "run_id": expected_rid,
            "yaml_thresholds": yaml_thresholds,
            "config_sha256": cfg_sha256,
            "errors": [f"unreadable convergence JSON: {exc}"],
        }

    if doc.get("run_id") != expected_rid:
        errors.append(f"convergence JSON run_id mismatch: {doc.get('run_id')} != {expected_rid}")
    if doc.get("converged") is not True:
        errors.append(f"convergence verdict is not True (got {doc.get('converged')!r})")
    if int(doc.get("n_chains", 0)) < 4:
        errors.append(f"n_chains < 4 (got {doc.get('n_chains')})")

    # Determine whether this is the documented preserved A01 baseline
    preserved_a01_mode = bool(
        allow_preserved_a01
        and expected_rid == "P3-A01_LCDM_6p"
        and doc.get("run_id") == "P3-A01_LCDM_6p"
        and doc.get("converged") is True
        and int(doc.get("total_steps_all_chains", 0)) >= 14000
        and doc.get("convergence_policy", "preserved_original_gate8_mandatory") == "preserved_original_gate8_mandatory"
    )
    eff_thresholds = dict(A01_ORIGINAL_GATE8_THRESHOLDS if preserved_a01_mode else yaml_thresholds)
    policy_label = "PRESERVED_A01_ORIGINAL_GATE8_MANDATORY" if preserved_a01_mode else "STRICT_YAML_CONFIGURED_THRESHOLDS"

    # Config authority SHA-256 check (required whenever recorded; also forbid weakened thresholds_used)
    doc_cfg_sha = doc.get("config_sha256")
    if doc_cfg_sha is not None and doc_cfg_sha != cfg_sha256:
        errors.append(f"config_sha256 mismatch: doc={doc_cfg_sha[:12]} != yaml={cfg_sha256[:12]}")

    doc_thr = doc.get("thresholds_used")
    if isinstance(doc_thr, dict) and not preserved_a01_mode:
        if float(doc_thr.get("target_Rminus1", 1.0)) > yaml_thresholds["target_Rminus1"] + 1e-12:
            errors.append(f"recorded target_Rminus1={doc_thr.get('target_Rminus1')} weaker than YAML {yaml_thresholds['target_Rminus1']}")
        if float(doc_thr.get("target_rhat", 2.0)) > yaml_thresholds["target_rhat"] + 1e-12:
            errors.append(f"recorded target_rhat={doc_thr.get('target_rhat')} weaker than YAML {yaml_thresholds['target_rhat']}")
        if float(doc_thr.get("target_bulk_ess", 0.0)) < yaml_thresholds["target_bulk_ess"] - 1e-12:
            errors.append(f"recorded target_bulk_ess={doc_thr.get('target_bulk_ess')} weaker than YAML {yaml_thresholds['target_bulk_ess']}")
        if float(doc_thr.get("target_tail_ess", 0.0)) < yaml_thresholds["target_tail_ess"] - 1e-12:
            errors.append(f"recorded target_tail_ess={doc_thr.get('target_tail_ess')} weaker than YAML {yaml_thresholds['target_tail_ess']}")

    # Actual threshold checks
    r1_val = doc.get("Rminus1_all_sampled")
    rhat_val = doc.get("max_rank_split_rhat_sampled")
    bess_val = doc.get("min_bulk_ess_sampled")
    tess_val = doc.get("min_tail_ess_sampled")

    if not (isinstance(r1_val, (int, float)) and math.isfinite(r1_val) and r1_val < eff_thresholds["target_Rminus1"]):
        errors.append(f"Rminus1_all_sampled={r1_val} failed < {eff_thresholds['target_Rminus1']}")
    if not (isinstance(rhat_val, (int, float)) and math.isfinite(rhat_val) and rhat_val < eff_thresholds["target_rhat"]):
        errors.append(f"max_rank_split_rhat_sampled={rhat_val} failed < {eff_thresholds['target_rhat']}")
    if not (isinstance(bess_val, (int, float)) and math.isfinite(bess_val) and bess_val >= eff_thresholds["target_bulk_ess"]):
        errors.append(f"min_bulk_ess_sampled={bess_val} failed >= {eff_thresholds['target_bulk_ess']}")
    if not (isinstance(tess_val, (int, float)) and math.isfinite(tess_val) and tess_val >= eff_thresholds["target_tail_ess"]):
        errors.append(f"min_tail_ess_sampled={tess_val} failed >= {eff_thresholds['target_tail_ess']}")

    # Validate 4 physical independent chain files
    init_vecs = []
    row_counts = []
    for k in range(1, 5):
        cf = chain_dir / f"{expected_rid}.{k}.txt"
        if not cf.exists() or cf.stat().st_size < 1024:
            errors.append(f"missing or too-small chain file: {cf.name}")
            continue
        with open(cf, "r", encoding="utf-8") as fh:
            hdr = fh.readline().strip()
            first_row = ""
            cnt = 0
            for ln in fh:
                s = ln.strip()
                if not s or s.startswith("#"):
                    continue
                if not first_row:
                    first_row = s
                cnt += 1
        if not hdr.startswith("#") or not first_row:
            errors.append(f"malformed header or empty data in {cf.name}")
            continue
        cols = hdr.lstrip("#").strip().split()
        missing = [p for p in expected_sampled if p not in cols]
        if missing:
            errors.append(f"{cf.name} missing configured parameters: {missing}")
            continue
        parts = [float(x) for x in first_row.split()]
        init_vecs.append(np.array([parts[cols.index(p)] for p in cosmo_params], dtype=np.float64))
        row_counts.append(cnt)

    if len(init_vecs) == 4:
        min_dist = min(float(np.linalg.norm(init_vecs[i] - init_vecs[j])) for i in range(4) for j in range(i + 1, 4))
        if min_dist <= 0.0:
            errors.append("chains do not have distinct independent starting states")
    if len(row_counts) == 4 and len(set(row_counts)) != 1:
        errors.append(f"unequal chain lengths across 4 ranks: {row_counts}")

    return {
        "passed": len(errors) == 0,
        "run_id": expected_rid,
        "policy": policy_label,
        "preserved_a01_mode": preserved_a01_mode,
        "config_sha256": cfg_sha256,
        "yaml_thresholds": yaml_thresholds,
        "effective_thresholds": eff_thresholds,
        "measured": {
            "Rminus1_all_sampled": r1_val,
            "max_rank_split_rhat_sampled": rhat_val,
            "min_bulk_ess_sampled": bess_val,
            "min_tail_ess_sampled": tess_val,
            "row_counts": row_counts,
        },
        "errors": errors,
    }


def main() -> None:
    if len(sys.argv) != 5:
        print("Usage: validate_ensemble_convergence.py <cfg_yaml> <conv_json> <chain_dir> <run_id>", file=sys.stderr)
        sys.exit(2)
    res = validate_ensemble_convergence(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
    if res["passed"]:
        m = res["measured"]
        thr = res["effective_thresholds"]
        print(
            f"[GATE PASS | {res['policy']}] {res['run_id']}: "
            f"R-1={m['Rminus1_all_sampled']:.5f} (<{thr['target_Rminus1']}), "
            f"Rhat={m['max_rank_split_rhat_sampled']:.5f} (<{thr['target_rhat']}), "
            f"BulkESS={m['min_bulk_ess_sampled']:.1f} (>={thr['target_bulk_ess']}), "
            f"TailESS={m['min_tail_ess_sampled']:.1f} (>={thr['target_tail_ess']}), "
            f"chains={m['row_counts']}"
        )
        sys.exit(0)
    else:
        print(f"[GATE REJECT] {res['run_id']}: {'; '.join(res['errors'])}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
