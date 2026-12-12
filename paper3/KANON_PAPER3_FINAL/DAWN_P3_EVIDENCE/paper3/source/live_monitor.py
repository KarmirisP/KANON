#!/usr/bin/env python3
"""
Gate MCMC-06 Live Monitoring Daemon & Status Reporter.

Periodically scans all configured MCMC runs under `chains/`, updates:
  - LIVE_STATUS.json
  - CHAIN_PROGRESS.csv
  - RUN_MANIFEST.json
  - logs/MASTER_PROGRESS.log

Can be invoked in single-shot mode (`--once`) or daemon mode (`--interval 60`).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import subprocess
import sys
import time
from pathlib import Path

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
sys.path.insert(0, str(BASE / "source"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from convergence_diagnostics import analyze_chain_set


def get_active_pids() -> list[dict]:
    out = []
    try:
        ps = subprocess.check_output(["ps", "-eo", "pid,pcpu,pmem,etime,args"], text=True)
        for line in ps.splitlines()[1:]:
            if "cobaya" in line or "run_mcmc" in line or "mpirun" in line or "kanon_mcmc_engine" in line:
                if "live_monitor.py" in line:
                    continue
                parts = line.strip().split(None, 4)
                if len(parts) == 5:
                    out.append({
                        "pid": int(parts[0]),
                        "cpu_pct": float(parts[1]),
                        "mem_pct": float(parts[2]),
                        "etime": parts[3],
                        "cmd": parts[4][:160],
                    })
    except Exception:
        pass
    return out


def scan_once() -> dict:
    manifest_path = BASE / "RUN_MANIFEST.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
    else:
        manifest = {"runs": {}}

    active_procs = get_active_pids()
    now_iso = dt.datetime.now(dt.timezone.utc).isoformat()
    runs_status = {}
    csv_rows = []

    for run_id, meta in manifest.get("runs", {}).items():
        prefix = Path(meta["chain_prefix"])
        sampled = meta.get("sampled_cosmo", [])
        derived = meta.get("derived_monitor", ["Omega_m", "sigma8", "S8", "rs_drag"])
        is_running = any(run_id in p["cmd"] or prefix.name in p["cmd"] for p in active_procs)
        if not is_running:
            # Also detect active sampling via recent chain/log mtime (< 900s) for sandboxed status checks on slower ETHOS runs
            now_ts = time.time()
            cand_files = list(prefix.parent.glob(f"{prefix.name}.*.txt")) + [BASE / "logs" / f"{run_id}.log"]
            if any(f.exists() and (now_ts - f.stat().st_mtime) < 900.0 for f in cand_files):
                is_running = True

        diag = analyze_chain_set(prefix, sampled, derived, slow_params=sampled)
        conv_file = prefix.parent / f"{prefix.name}.convergence.json"
        if diag.get("n_chains", 0) == 0:
            state = "RUNNING_INIT" if is_running else meta.get("status", "QUEUED")
        elif is_running and not conv_file.exists():
            state = "RUNNING"
        elif conv_file.exists() and diag.get("converged_strict", False):
            state = "CONVERGED"
        elif is_running:
            state = "RUNNING"
        else:
            state = "STOPPED_UNCONVERGED" if meta.get("status") != "CONVERGED" else "CONVERGED"

        r1 = diag.get("cobaya_Rminus1_reported")
        if r1 is None:
            r1 = diag.get("computed_Rminus1_sampled")

        row = {
            "timestamp_utc": now_iso,
            "run_id": run_id,
            "priority": meta.get("priority", ""),
            "state": state,
            "n_chains": diag.get("n_chains", 0),
            "stored_iterations": diag.get("total_stored_iterations", 0),
            "accepted_samples": diag.get("total_accepted_samples", 0),
            "total_steps": round(diag.get("total_mcmc_steps", 0.0), 1),
            "slow_acceptance_rate": round(diag.get("acceptance_rate", 0.0), 4),
            "empirical_slow_transition_rate": round(diag.get("empirical_slow_transition_rate", 0.0), 4),
            "acceptance_rate": round(diag.get("acceptance_rate", 0.0), 4),
            "Rminus1": round(r1, 5) if (r1 is not None and r1 == r1) else None,
            "max_rhat_sampled": round(diag.get("max_rank_split_rhat_sampled", float("nan")), 5) if diag.get("n_chains", 0) >= 2 else None,
            "min_bulk_ess_sampled": round(diag.get("min_bulk_ess_sampled", 0.0), 1),
            "min_tail_ess_sampled": round(diag.get("min_tail_ess_sampled", 0.0), 1),
            "best_chi2_data": round(diag.get("best_chain_chi2_data", float("inf")), 4) if diag.get("n_chains", 0) > 0 else None,
            "converged_strict": diag.get("converged_strict", False),
        }
        runs_status[run_id] = row
        csv_rows.append(row)

    status_doc = {
        "updated_utc": now_iso,
        "active_processes": active_procs,
        "runs": runs_status,
    }
    tmp_st = BASE / f".LIVE_STATUS.json.tmp.{os.getpid()}"
    with open(tmp_st, "w", encoding="utf-8") as sfh:
        sfh.write(json.dumps(status_doc, indent=2) + "\n")
        sfh.flush()
        os.fsync(sfh.fileno())
    os.replace(tmp_st, BASE / "LIVE_STATUS.json")

    if csv_rows:
        csv_path = BASE / "CHAIN_PROGRESS.csv"
        write_hdr = not csv_path.exists()
        with open(csv_path, "a", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
            if write_hdr:
                w.writeheader()
            for r in csv_rows:
                w.writerow(r)

        log_lines = [f"[{now_iso}] Active={len(active_procs)}"]
        for r in csv_rows:
            log_lines.append(
                f"  {r['run_id']:28s} {r['state']:14s} ch={r['n_chains']} acc={r['accepted_samples']:6d} "
                f"rate={r['acceptance_rate']:.3f} R-1={r['Rminus1']} Rhat={r['max_rhat_sampled']} "
                f"BulkESS={r['min_bulk_ess_sampled']} TailESS={r['min_tail_ess_sampled']} chi2={r['best_chi2_data']}"
            )
        with open(BASE / "logs/MASTER_PROGRESS.log", "a", encoding="utf-8") as fh:
            fh.write("\n".join(log_lines) + "\n")

    return status_doc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--interval", type=int, default=60)
    args = ap.parse_args()
    if args.once:
        scan_once()
        return
    while True:
        scan_once()
        time.sleep(args.interval)


if __name__ == "__main__":
    main()
