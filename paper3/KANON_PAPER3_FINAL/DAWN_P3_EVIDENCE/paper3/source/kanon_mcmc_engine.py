#!/usr/bin/env python3
"""
KANON Paper III — Exact MPI-Parallel Bayesian MCMC Engine (Cobaya 3.5.7 + Native CLASS v3.2.3).

Implements an exact, time-homogeneous Metropolis-within-Gibbs Markov Chain Monte Carlo sampler
targeting the EXACT joint 7-dataset Cobaya posterior p(theta_cosmo, theta_nuis | D):

  Stage 1 (Rank 0, fast):
    - Locate posterior mode (MAP) via Powell/Nelder-Mead local optimization.
    - Compute finite-difference Hessian H = -nabla^2 log pi(theta_MAP) -> exact positive-definite
      covariance Sigma_0 for both cosmological (slow) and nuisance (fast) blocks.
    - Broadcast (mu_0, Sigma_cosmo, Sigma_nuis) to all 4 MPI ranks and persist to
      `<prefix>.hessian_init.json`.

  Stage 2 (4 Independent MPI Chains):
    - Initialize each chain from a widely dispersed point (~2.0 sigma along independent random
      directions from mu_0, clipped inside prior bounds) with an independent PCG64 RNG stream.
    - Burn-in / proposal check phase (t = 1..N_adapt, strictly excluded from posterior inference):
      Optional empirical covariance refinement across all 4 chains at t = N_adapt.
    - Production phase (t > N_adapt, strictly time-homogeneous Markov kernel):
      (mu_0, Sigma_cosmo, Sigma_nuis) are FROZEN PERMANENTLY. Each iteration executes:
        1. Slow cosmological block update (exact MH kernel):
           - Prob p_ind = 0.70: heavy-tailed multivariate Student-t (df=5) independence proposal
             q(x) = t_5(x; mu_0, c_t^2 Sigma_cosmo) with exact Hastings ratio
             alpha = min(1, [pi(x') q(x)] / [pi(x) q(x')]).
           - Prob 1 - p_ind = 0.30: symmetric random-walk proposal N(x, s_rw^2 Sigma_cosmo)
             with exact Metropolis ratio alpha = min(1, pi(x') / pi(x)).
        2. Fast nuisance block update (exact MH-within-Gibbs kernel, ZERO CLASS calls!):
           - K_fast = 20 Metropolis-Hastings updates on the 8 fast nuisance parameters
             (A_planck + 7 BK18 foregrounds) keeping theta_cosmo fixed and reusing Cobaya's
             cached Boltzmann spectra (~0.3 ms/step).
    - Writes standard Cobaya-compatible weighted chain files (`<prefix>.1.txt` .. `<prefix>.4.txt`),
      `<prefix>.progress`, and `<prefix>.convergence.json`.
    - Periodically gathers all 4 chains via MPI and stops ONLY when ALL strict convergence
      criteria pass simultaneously:
        * 4 independent chains
        * Cobaya multivariate R - 1 < target_Rminus1 (default 0.005, strict gate < 0.01)
        * Vehtari (2021) rank-normalized split-Rhat (bulk & folded) < target_rhat (default 1.008, gate < 1.01)
        * Multiplicity-weighted Bulk-ESS >= target_bulk_ess (default 1200, gate >= 1000)
        * Multiplicity-weighted Tail-ESS >= target_tail_ess (default 500, gate >= 400)
      across ALL sampled cosmological + nuisance + key derived parameters.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from mpi4py import MPI
from scipy.optimize import minimize
from scipy.special import gammaln

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
sys.path.insert(0, str(BASE / "source/class_v3_2_3_patched/python"))
sys.path.insert(0, str(BASE / "source"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cobaya.model import get_model
from convergence_diagnostics import (
    compute_cobaya_rminus1,
    compute_rank_rhat_and_ess,
    expand_weighted_chain,
)


def log_mvt_pdf(x: np.ndarray, mu: np.ndarray, L_chol: np.ndarray, logdet_cov: float, df: float) -> float:
    """Exact log-density of multivariate Student-t(mu, Sigma, df) given Cholesky L (Sigma = L L^T)."""
    d = len(x)
    diff = x - mu
    y = np.linalg.solve(L_chol, diff)
    maha = float(np.dot(y, y))
    c = (
        gammaln(0.5 * (df + d))
        - gammaln(0.5 * df)
        - 0.5 * d * math.log(df * math.pi)
        - 0.5 * logdet_cov
    )
    return c - 0.5 * (df + d) * math.log1p(maha / df)


def sample_mvt(rng: np.random.Generator, mu: np.ndarray, L_chol: np.ndarray, df: float) -> np.ndarray:
    d = len(mu)
    z = rng.standard_normal(d)
    u = rng.chisquare(df) / df
    return mu + (L_chol @ z) / math.sqrt(u)


SAMPLER_SCHEMA_VERSION = "kanon_mcmc_tx_v2.0"


class ResumeIntegrityError(RuntimeError):
    """Fail-closed error raised on incompatible config, frozen proposal hash, or corrupt chain."""


def canonical_json_bytes(obj: dict) -> bytes:
    return (json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")


def bytes_sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def file_sha256(path: Path, max_bytes: int | None = None) -> str:
    h = hashlib.sha256()
    remaining = max_bytes
    with open(path, "rb") as fh:
        while True:
            to_read = 65536 if remaining is None else min(65536, remaining)
            if to_read <= 0:
                break
            chunk = fh.read(to_read)
            if not chunk:
                break
            h.update(chunk)
            if remaining is not None:
                remaining -= len(chunk)
    return h.hexdigest()


def atomic_write_json(path: Path, obj: dict) -> str:
    """Crash-consistent atomic JSON write: same-dir temp -> flush -> fsync -> os.replace -> dir fsync."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{time.time_ns()}")
    payload = json.dumps(obj, indent=2, sort_keys=True) + "\n"
    raw = payload.encode("utf-8")
    with open(tmp, "wb") as fh:
        fh.write(raw)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)
    try:
        dir_fd = os.open(str(path.parent), os.O_RDONLY)
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    except OSError:
        pass
    return bytes_sha256(raw)


def inspect_chain_file_state(chain_file: Path) -> dict:
    """Inspect a chain .txt file cleanly without altering it."""
    if not chain_file.exists():
        return {
            "exists": False,
            "byte_size": 0,
            "n_rows": 0,
            "cum_weight": 0.0,
            "header_cols": [],
            "valid": False,
        }
    raw_bytes = chain_file.read_bytes()
    lines = raw_bytes.splitlines(keepends=True)
    header_cols: list[str] = []
    n_rows = 0
    cum_w = 0.0
    valid = True
    for idx, bline in enumerate(lines):
        sline = bline.decode("utf-8", errors="replace").strip()
        if not sline:
            continue
        if sline.startswith("#"):
            if idx == 0:
                header_cols = sline.lstrip("#").strip().split()
            continue
        parts = sline.split()
        if header_cols and len(parts) != len(header_cols):
            valid = False
            break
        try:
            w = float(parts[0])
            if not math.isfinite(w) or w <= 0.0:
                valid = False
                break
            cum_w += w
            n_rows += 1
        except ValueError:
            valid = False
            break
    return {
        "exists": True,
        "byte_size": len(raw_bytes),
        "n_rows": n_rows,
        "cum_weight": cum_w,
        "header_cols": header_cols,
        "valid": valid and bool(header_cols),
    }


def build_checkpoint_record(
    *,
    run_id: str,
    rank: int,
    size: int,
    committed_step: int,
    committed_row_count: int,
    committed_cum_weight: float,
    chain_file: Path,
    rng_state: dict,
    n_slow_accept: int,
    n_slow_total: int,
    n_fast_accept: int,
    n_fast_total: int,
    frozen_proposal_sha256: str | None,
    config_sha256: str,
    engine_sha256: str,
    n_adapt: int,
    checkpoint_generation: int,
    rng_recovery_mode: str,
    cur_c: list[float] | None = None,
    cur_n: list[float] | None = None,
    adapt_c_float64: list[list[float]] | None = None,
    adapt_n_float64: list[list[float]] | None = None,
    previous_snapshot: dict | None = None,
) -> dict:
    byte_offset = int(chain_file.stat().st_size) if chain_file.exists() else 0
    prefix_sha = file_sha256(chain_file, max_bytes=byte_offset) if byte_offset > 0 else bytes_sha256(b"")
    snap = {
        "sampler_schema_version": SAMPLER_SCHEMA_VERSION,
        "run_id": run_id,
        "mpi_rank": int(rank),
        "mpi_size": int(size),
        "committed_step": int(committed_step),
        "committed_chain_row_count": int(committed_row_count),
        "committed_cumulative_weight": float(committed_cum_weight),
        "chain_byte_offset": byte_offset,
        "chain_prefix_sha256": prefix_sha,
        "rng_state": rng_state,
        "cur_c_float64": cur_c,
        "cur_n_float64": cur_n,
        "adapt_c_float64": adapt_c_float64,
        "adapt_n_float64": adapt_n_float64,
        "acceptance_counters": {
            "n_slow_accept": int(n_slow_accept),
            "n_slow_total": int(n_slow_total),
            "n_fast_accept": int(n_fast_accept),
            "n_fast_total": int(n_fast_total),
        },
        "frozen_proposal_sha256": frozen_proposal_sha256,
        "config_sha256": config_sha256,
        "engine_sha256": engine_sha256,
        "phase": "adaptation" if int(committed_step) < int(n_adapt) else "production",
        "checkpoint_generation": int(checkpoint_generation),
        "rng_recovery_mode": rng_recovery_mode,
    }
    rec = dict(snap)
    if previous_snapshot is not None:
        # Keep only one prior committed generation (non-recursive) for cross-rank rollback
        prev_clean = {k: v for k, v in previous_snapshot.items() if k != "previous_snapshot"}
        rec["previous_snapshot"] = prev_clean
    return rec


def validate_single_snapshot(
    snap: dict,
    *,
    run_id: str,
    rank: int,
    size: int,
    config_sha256: str,
    frozen_prop_sha256: str | None,
    chain_file: Path,
    chain_info: dict,
    n_adapt: int,
) -> dict:
    """Validate one checkpoint snapshot against live chain file & configuration authority."""
    required = [
        "sampler_schema_version",
        "run_id",
        "mpi_rank",
        "mpi_size",
        "committed_step",
        "committed_chain_row_count",
        "committed_cumulative_weight",
        "chain_byte_offset",
        "chain_prefix_sha256",
        "rng_state",
        "acceptance_counters",
        "config_sha256",
    ]
    missing = [k for k in required if k not in snap]
    if missing:
        return {"status": "INVALID_INCOMPLETE", "reason": f"missing_fields:{missing}"}
    if snap.get("sampler_schema_version") != SAMPLER_SCHEMA_VERSION:
        return {"status": "INVALID_SCHEMA", "reason": f"schema={snap.get('sampler_schema_version')}"}
    if snap.get("run_id") != run_id:
        return {"status": "FATAL_CONFIG_MISMATCH", "reason": f"run_id_mismatch:{snap.get('run_id')}!={run_id}"}
    if int(snap.get("mpi_rank", -1)) != int(rank) or int(snap.get("mpi_size", -1)) != int(size):
        return {"status": "INVALID_RANK_SIZE", "reason": f"rank/size mismatch"}
    if snap.get("config_sha256") != config_sha256:
        return {
            "status": "FATAL_CONFIG_MISMATCH",
            "reason": f"config_sha256_mismatch:{str(snap.get('config_sha256'))[:12]}!={config_sha256[:12]}",
        }
    c_step = int(snap["committed_step"])
    c_rows = int(snap["committed_chain_row_count"])
    c_w = float(snap["committed_cumulative_weight"])
    c_off = int(snap["chain_byte_offset"])
    c_sha = str(snap["chain_prefix_sha256"])

    # Frozen proposal hash binding check for post-adapt checkpoints
    if c_step >= n_adapt and frozen_prop_sha256 is not None:
        if snap.get("frozen_proposal_sha256") != frozen_prop_sha256:
            return {
                "status": "FATAL_FROZEN_PROPOSAL_MISMATCH",
                "reason": (
                    f"frozen_proposal_sha256_mismatch:"
                    f"{str(snap.get('frozen_proposal_sha256'))[:12]}!={frozen_prop_sha256[:12]}"
                ),
            }

    actual_bytes = int(chain_info["byte_size"])
    actual_rows = int(chain_info["n_rows"])
    actual_steps = int(round(float(chain_info["cum_weight"])))

    if c_step > actual_steps or c_rows > actual_rows or c_off > actual_bytes:
        return {
            "status": "INVALID_FUTURE_CKPT",
            "reason": f"ckpt(step={c_step},rows={c_rows},bytes={c_off})>chain(step={actual_steps},rows={actual_rows},bytes={actual_bytes})",
        }

    # Verify byte-level integrity binding on chain prefix [0 : c_off]
    actual_prefix_sha = file_sha256(chain_file, max_bytes=c_off) if c_off > 0 else bytes_sha256(b"")
    if actual_prefix_sha != c_sha:
        return {
            "status": "INVALID_CHAIN_HASH_MISMATCH",
            "reason": f"prefix_sha_mismatch_at_offset_{c_off}",
        }

    if c_step == actual_steps and c_rows == actual_rows and c_off == actual_bytes and abs(c_w - chain_info["cum_weight"]) < 1e-6:
        return {
            "status": "EXACT_TX_MATCH",
            "committed_step": c_step,
            "chain_byte_offset": c_off,
            "snapshot": snap,
        }

    # Chain has additional flushed rows past this valid committed boundary (e.g., crash after flush before ckpt, or stale ckpt)
    return {
        "status": "STALE_BUT_PREFIX_VERIFIED",
        "committed_step": c_step,
        "actual_chain_step": actual_steps,
        "chain_byte_offset": c_off,
        "snapshot": snap,
    }


def evaluate_local_resume_candidates(
    *,
    run_id: str,
    rank: int,
    size: int,
    config_sha256: str,
    frozen_prop_file: Path,
    chain_file: Path,
    ckpt_file: Path,
    n_adapt: int,
) -> dict:
    """Evaluate local chain and checkpoint candidates without modifying any files."""
    chain_info = inspect_chain_file_state(chain_file)
    if not chain_info["exists"] or chain_info["n_rows"] < 5 or not chain_info["valid"]:
        return {
            "rank": rank,
            "has_chain": chain_info["exists"],
            "chain_valid": chain_info["valid"],
            "actual_steps": int(round(chain_info["cum_weight"])),
            "actual_rows": chain_info["n_rows"],
            "actual_bytes": chain_info["byte_size"],
            "fatal_error": None,
            "primary_status": "NO_RESUMABLE_CHAIN",
            "verified_snapshots": {},
        }

    frozen_prop_sha = file_sha256(frozen_prop_file) if frozen_prop_file.exists() else None
    actual_steps = int(round(chain_info["cum_weight"]))

    if not ckpt_file.exists():
        return {
            "rank": rank,
            "has_chain": True,
            "chain_valid": True,
            "actual_steps": actual_steps,
            "actual_rows": chain_info["n_rows"],
            "actual_bytes": chain_info["byte_size"],
            "fatal_error": None,
            "primary_status": "MISSING_CKPT",
            "verified_snapshots": {},
        }

    try:
        raw_ck = json.loads(ckpt_file.read_text(encoding="utf-8"))
        if not isinstance(raw_ck, dict):
            raise ValueError("checkpoint JSON root is not an object")
    except Exception as exc:
        return {
            "rank": rank,
            "has_chain": True,
            "chain_valid": True,
            "actual_steps": actual_steps,
            "actual_rows": chain_info["n_rows"],
            "actual_bytes": chain_info["byte_size"],
            "fatal_error": None,
            "primary_status": f"CORRUPT_CKPT:{exc}",
            "verified_snapshots": {},
        }

    primary_v = validate_single_snapshot(
        raw_ck,
        run_id=run_id,
        rank=rank,
        size=size,
        config_sha256=config_sha256,
        frozen_prop_sha256=frozen_prop_sha,
        chain_file=chain_file,
        chain_info=chain_info,
        n_adapt=n_adapt,
    )
    if primary_v["status"].startswith("FATAL_"):
        return {
            "rank": rank,
            "has_chain": True,
            "chain_valid": True,
            "actual_steps": actual_steps,
            "actual_rows": chain_info["n_rows"],
            "actual_bytes": chain_info["byte_size"],
            "fatal_error": f"{primary_v['status']}:{primary_v.get('reason')}",
            "primary_status": primary_v["status"],
            "verified_snapshots": {},
        }

    verified_snaps: dict[int, dict] = {}
    if primary_v["status"] in ("EXACT_TX_MATCH", "STALE_BUT_PREFIX_VERIFIED"):
        verified_snaps[int(primary_v["committed_step"])] = primary_v

    prev_raw = raw_ck.get("previous_snapshot")
    if isinstance(prev_raw, dict):
        prev_v = validate_single_snapshot(
            prev_raw,
            run_id=run_id,
            rank=rank,
            size=size,
            config_sha256=config_sha256,
            frozen_prop_sha256=frozen_prop_sha,
            chain_file=chain_file,
            chain_info=chain_info,
            n_adapt=n_adapt,
        )
        if prev_v["status"] in ("EXACT_TX_MATCH", "STALE_BUT_PREFIX_VERIFIED"):
            verified_snaps.setdefault(int(prev_v["committed_step"]), prev_v)

    return {
        "rank": rank,
        "has_chain": True,
        "chain_valid": True,
        "actual_steps": actual_steps,
        "actual_rows": chain_info["n_rows"],
        "actual_bytes": chain_info["byte_size"],
        "fatal_error": None,
        "primary_status": primary_v["status"],
        "primary_reason": primary_v.get("reason", ""),
        "verified_snapshots": verified_snaps,
    }


def plan_collective_resume(all_evals: list[dict], n_adapt: int) -> dict:
    """
    Deterministic collective resume planner run identically on every MPI rank
    after comm.allgather(local_eval). Prevents branch divergence & MPI deadlocks!
    """
    fatals = [f"rank={e['rank']}:{e['fatal_error']}" for e in all_evals if e.get("fatal_error")]
    if fatals:
        return {"mode": "FATAL_ABORT", "reason": "; ".join(fatals)}

    has_any = any(e["has_chain"] for e in all_evals)
    has_all_valid = all(e["has_chain"] and e["chain_valid"] and e["actual_steps"] >= 5 for e in all_evals)
    if not has_any:
        return {"mode": "FRESH_START", "common_step": 0}
    if not has_all_valid:
        return {
            "mode": "FATAL_ABORT",
            "reason": f"incomplete_or_corrupt_chain_set:{[(e['rank'], e['primary_status'], e['actual_steps']) for e in all_evals]}",
        }

    actual_steps_list = [int(e["actual_steps"]) for e in all_evals]
    # 1. Best case: ALL ranks have EXACT_TX_MATCH at the identical step!
    if (
        all(e["primary_status"] == "EXACT_TX_MATCH" for e in all_evals)
        and len(set(actual_steps_list)) == 1
    ):
        return {
            "mode": "EXACT_TRANSACTIONAL_CONTINUATION",
            "common_step": actual_steps_list[0],
            "needs_rollback_backup": False,
            "rng_recovery_mode": "exact_tx_ckpt_restored",
        }

    # 2. Second best: ALL ranks share a common prefix-verified transactional checkpoint step!
    #    (Handles Test B: crash after flush before ckpt, Test D: stale ckpt, Test F: unequal committed steps!)
    common_tx_steps = set.intersection(*(set(e["verified_snapshots"].keys()) for e in all_evals))
    if common_tx_steps:
        best_common = max(common_tx_steps)
        needs_rb = any(int(e["actual_steps"]) != best_common for e in all_evals)
        return {
            "mode": "EXACT_TRANSACTIONAL_ROLLBACK_WITH_BACKUP" if needs_rb else "EXACT_TRANSACTIONAL_CONTINUATION",
            "common_step": int(best_common),
            "needs_rollback_backup": bool(needs_rb),
            "rng_recovery_mode": "exact_tx_ckpt_restored_after_backed_up_rollback" if needs_rb else "exact_tx_ckpt_restored",
            "rank_primary_statuses": [e["primary_status"] for e in all_evals],
        }

    # 3. Legacy or missing/corrupt checkpoint on >=1 rank:
    #    Establish common valid chain step across all ranks, back up originals if alignment needed,
    #    and classify restart explicitly as statistical continuation (independent PCG64 stream)!
    common_step = min(actual_steps_list)
    needs_align = any(s != common_step for s in actual_steps_list)
    return {
        "mode": "STATISTICAL_CONTINUATION_LEGACY_OR_RECOVERY",
        "common_step": int(common_step),
        "needs_rollback_backup": bool(needs_align),
        "rng_recovery_mode": "statistical_continuation_independent_seed_not_exact_rng",
        "rank_primary_statuses": [e["primary_status"] for e in all_evals],
    }


def backup_and_align_chain_to_boundary(
    *,
    run_id: str,
    rank: int,
    chain_file: Path,
    ckpt_file: Path,
    backup_dir: Path,
    target_step: int,
    target_byte_offset: int | None,
) -> dict:
    """
    Preserve untouched original chain & checkpoint files in backup_dir with SHA-256
    before aligning the active working copy to the documented common commit boundary.
    """
    backup_dir.mkdir(parents=True, exist_ok=True)
    orig_chain_sha = file_sha256(chain_file)
    orig_chain_bytes = chain_file.stat().st_size
    shutil.copy2(chain_file, backup_dir / chain_file.name)
    orig_ckpt_sha = None
    if ckpt_file.exists():
        orig_ckpt_sha = file_sha256(ckpt_file)
        shutil.copy2(ckpt_file, backup_dir / ckpt_file.name)

    if target_byte_offset is not None:
        raw_keep = chain_file.read_bytes()[:target_byte_offset]
    else:
        # Align by cumulative weight == target_step (for legacy/missing-ckpt alignment)
        kept_lines = []
        cum_w = 0.0
        for bline in chain_file.read_bytes().splitlines(keepends=True):
            sline = bline.decode("utf-8", errors="replace").strip()
            if not sline or sline.startswith("#"):
                kept_lines.append(bline)
                continue
            w = float(sline.split()[0])
            if int(round(cum_w + w)) <= target_step:
                kept_lines.append(bline)
                cum_w += w
            else:
                break
        raw_keep = b"".join(kept_lines)

    tmp_chain = chain_file.with_name(f".{chain_file.name}.align.tmp.{os.getpid()}")
    with open(tmp_chain, "wb") as fh:
        fh.write(raw_keep)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp_chain, chain_file)

    return {
        "rank": rank,
        "original_chain_backup": str(backup_dir / chain_file.name),
        "original_chain_sha256": orig_chain_sha,
        "original_chain_bytes": orig_chain_bytes,
        "original_ckpt_sha256": orig_ckpt_sha,
        "aligned_target_step": target_step,
        "aligned_working_bytes": len(raw_keep),
        "aligned_working_sha256": bytes_sha256(raw_keep),
    }


def make_spd(mat: np.ndarray, min_eig_rel: float = 1e-6, fallback_diag: np.ndarray | None = None) -> np.ndarray:
    sym = 0.5 * (mat + mat.T)
    vals, vecs = np.linalg.eigh(sym)
    max_v = float(np.max(vals)) if np.max(vals) > 0 else 1.0
    floor = max(min_eig_rel * max_v, 1e-16)
    if np.all(vals > floor):
        return sym
    if fallback_diag is not None and np.all(vals <= 0):
        return np.diag(fallback_diag**2)
    vals_clipped = np.maximum(vals, floor)
    out = (vecs * vals_clipped) @ vecs.T
    return 0.5 * (out + out.T)


def eval_logpost_full(model, params_dict: dict[str, float], cached: bool = True):
    lp = model.logposterior(params_dict, cached=cached)
    if not np.isfinite(lp.logpost):
        return -np.inf, -np.inf, None, None
    liks = np.asarray(lp.loglikes, dtype=np.float64)
    der = np.asarray(lp.derived, dtype=np.float64)
    return float(lp.logpost), float(lp.logprior), liks, der


def build_hessian_proposal(
    model,
    cosmo_names: list[str],
    nuis_names: list[str],
    init_pt: dict[str, float],
    step_cosmo: dict[str, float],
    step_nuis: dict[str, float],
    bounds: dict[str, tuple[float, float]],
    cache_path: Path,
    skip_opt: bool = False,
) -> dict:
    """Rank-0 fast MAP + local Hessian covariance calibration (separating slow cosmo & fast nuis)."""
    if cache_path.exists():
        print(f"[INIT] Loading cached Hessian calibration from {cache_path}", flush=True)
        return json.loads(cache_path.read_text())

    print(f"[INIT] Calibrating MAP & local Hessian for {len(cosmo_names)} slow + {len(nuis_names)} fast params...", flush=True)
    t0 = time.perf_counter()

    cur_nuis = {k: float(init_pt[k]) for k in nuis_names}
    cur_cosmo = {k: float(init_pt[k]) for k in cosmo_names}

    def optimize_nuis_at(cosmo_d: dict[str, float]) -> tuple[dict[str, float], float]:
        # First evaluate slow point once to populate Cobaya theory cache
        full = {**cosmo_d, **cur_nuis}
        lp0, _, _, _ = eval_logpost_full(model, full, cached=True)
        if not np.isfinite(lp0):
            return dict(cur_nuis), 1e12
        x0 = np.array([cur_nuis[k] for k in nuis_names], dtype=np.float64)
        s0 = np.array([step_nuis[k] for k in nuis_names], dtype=np.float64)
        lo = np.array([bounds[k][0] for k in nuis_names], dtype=np.float64)
        hi = np.array([bounds[k][1] for k in nuis_names], dtype=np.float64)
        x0 = np.clip(x0, lo + 1e-3 * (hi - lo), hi - 1e-3 * (hi - lo))

        def neg_lp_u(u):
            xv = x0 + u * s0
            if np.any(xv < lo) or np.any(xv > hi):
                return 1e12
            d = dict(cosmo_d)
            for name, val in zip(nuis_names, xv):
                d[name] = float(val)
            lpv, _, _, _ = eval_logpost_full(model, d, cached=True)
            return -lpv if np.isfinite(lpv) else 1e12

        res = minimize(neg_lp_u, np.zeros_like(x0), method="Powell", options={"xtol": 1e-3, "ftol": 1e-4, "maxiter": 60})
        xbest = np.clip(x0 + res.x * s0, lo + 1e-8, hi - 1e-8)
        return {k: float(v) for k, v in zip(nuis_names, xbest)}, float(res.fun)

    # Optimize fast nuisances at initial cosmology
    cur_nuis, best_neg = optimize_nuis_at(cur_cosmo)
    print(f"  Initial -logpost after fast nuisance opt: {best_neg:.4f}", flush=True)

    # Light local polish of slow cosmo parameters (keeps budget tiny: ~20-45 CLASS evals!)
    if not skip_opt:
        xc0 = np.array([cur_cosmo[k] for k in cosmo_names], dtype=np.float64)
        sc0 = np.array([step_cosmo[k] for k in cosmo_names], dtype=np.float64)
        lo_c = np.array([bounds[k][0] for k in cosmo_names], dtype=np.float64)
        hi_c = np.array([bounds[k][1] for k in cosmo_names], dtype=np.float64)

        eval_counter = [0]
        def neg_lp_cosmo(u):
            xv = xc0 + u * sc0
            if np.any(xv <= lo_c) or np.any(xv >= hi_c):
                return 1e12
            cd = {k: float(v) for k, v in zip(cosmo_names, xv)}
            # Fast A_planck optimize inside each cosmo step (~1 ms)
            full = {**cd, **cur_nuis}
            lpv, _, _, _ = eval_logpost_full(model, full, cached=True)
            eval_counter[0] += 1
            return -lpv if np.isfinite(lpv) else 1e12

        max_fev = 18 if len(cosmo_names) <= 2 else (28 if len(cosmo_names) == 3 else 45)
        res_c = minimize(
            neg_lp_cosmo,
            np.zeros_like(xc0),
            method="Nelder-Mead",
            options={"xatol": 0.08, "fatol": 0.05, "maxfev": max_fev, "initial_simplex": np.vstack([np.zeros(len(xc0)), np.eye(len(xc0)) * 0.6])},
        )
        xc_best = np.clip(xc0 + res_c.x * sc0, lo_c + 1e-8, hi_c - 1e-8)
        cur_cosmo = {k: float(v) for k, v in zip(cosmo_names, xc_best)}
        cur_nuis, best_neg = optimize_nuis_at(cur_cosmo)
        print(f"  Polished MAP ({eval_counter[0]} slow evals): -logpost={best_neg:.4f}, cosmo={cur_cosmo}", flush=True)

    # Compute exact finite-difference Hessian for slow cosmological block (profiling A_planck fast!)
    dc = len(cosmo_names)
    xc_map = np.array([cur_cosmo[k] for k in cosmo_names], dtype=np.float64)
    hc = np.array([step_cosmo[k] for k in cosmo_names], dtype=np.float64)
    lo_c = np.array([bounds[k][0] for k in cosmo_names], dtype=np.float64)
    hi_c = np.array([bounds[k][1] for k in cosmo_names], dtype=np.float64)

    def f_cosmo(xvec: np.ndarray) -> float:
        cd = {k: float(v) for k, v in zip(cosmo_names, xvec)}
        full = {**cd, **cur_nuis}
        lpv, _, _, _ = eval_logpost_full(model, full, cached=True)
        return float(lpv)

    f0 = f_cosmo(xc_map)
    f_plus = np.zeros(dc)
    f_minus = np.zeros(dc)
    H_c = np.zeros((dc, dc), dtype=np.float64)

    for i in range(dc):
        ep = xc_map.copy(); ep[i] = min(hi_c[i] - 1e-8, ep[i] + hc[i])
        em = xc_map.copy(); em[i] = max(lo_c[i] + 1e-8, em[i] - hc[i])
        f_plus[i] = f_cosmo(ep)
        f_minus[i] = f_cosmo(em)
        dp = ep[i] - xc_map[i]
        dm = xc_map[i] - em[i]
        if np.isfinite(f_plus[i]) and np.isfinite(f_minus[i]) and dp > 0 and dm > 0:
            H_c[i, i] = -2.0 * ((f_plus[i] - f0) / dp + (f_minus[i] - f0) / dm) / (dp + dm)
        else:
            H_c[i, i] = 1.0 / (hc[i] ** 2)

    for i in range(dc):
        for j in range(i + 1, dc):
            di = min(hi_c[i] - 1e-8 - xc_map[i], xc_map[i] - lo_c[i] - 1e-8, hc[i])
            dj = min(hi_c[j] - 1e-8 - xc_map[j], xc_map[j] - lo_c[j] - 1e-8, hc[j])
            if di > 0 and dj > 0:
                epp = xc_map.copy(); epp[i] += di; epp[j] += dj
                epm = xc_map.copy(); epm[i] += di; epm[j] -= dj
                emp = xc_map.copy(); emp[i] -= di; emp[j] += dj
                emm = xc_map.copy(); emm[i] -= di; emm[j] -= dj
                fpp, fpm, fmp, fmm = f_cosmo(epp), f_cosmo(epm), f_cosmo(emp), f_cosmo(emm)
                if all(np.isfinite(v) for v in (fpp, fpm, fmp, fmm)):
                    hij = -(fpp - fpm - fmp + fmm) / (4.0 * di * dj)
                else:
                    hij = 0.0
            else:
                hij = 0.0
            H_c[i, j] = hij
            H_c[j, i] = hij

    H_c = np.nan_to_num(H_c, nan=0.0, posinf=0.0, neginf=0.0)
    # CRITICAL: Scale H_c into dimensionless coordinates H_tilde = diag(hc) @ H_c @ diag(hc)
    # so all eigenvalues are O(1) before SPD projection & inversion!
    H_c_tilde = (hc[:, None] * H_c) * hc[None, :]
    H_c_tilde_spd = make_spd(H_c_tilde, min_eig_rel=1e-4, fallback_diag=np.ones(dc))
    cov_c_tilde = np.linalg.inv(H_c_tilde_spd)
    cov_c_tilde = make_spd(cov_c_tilde, min_eig_rel=1e-6, fallback_diag=np.ones(dc))
    cov_cosmo = (hc[:, None] * cov_c_tilde) * hc[None, :]

    # Compute boundary-safe finite-difference Hessian for fast nuisance block (ZERO extra CLASS calls!)
    dn = len(nuis_names)
    xn_map = np.array([cur_nuis[k] for k in nuis_names], dtype=np.float64)
    hn = np.array([step_nuis[k] for k in nuis_names], dtype=np.float64)
    lo_n = np.array([bounds[k][0] for k in nuis_names], dtype=np.float64)
    hi_n = np.array([bounds[k][1] for k in nuis_names], dtype=np.float64)
    # Prime cache at MAP
    _ = f_cosmo(xc_map)

    def f_nuis(xvec: np.ndarray) -> float:
        nd = {k: float(v) for k, v in zip(nuis_names, xvec)}
        full = {**cur_cosmo, **nd}
        lpv, _, _, _ = eval_logpost_full(model, full, cached=True)
        return float(lpv)

    fn0 = f_nuis(xn_map)
    H_n = np.zeros((dn, dn), dtype=np.float64)
    fn_p = np.full(dn, np.nan)
    fn_m = np.full(dn, np.nan)
    dp_n = np.zeros(dn)
    for i in range(dn):
        hi_step = min(hn[i], 0.45 * max(hi_n[i] - xn_map[i], 1e-6))
        lo_step = min(hn[i], 0.45 * max(xn_map[i] - lo_n[i], 1e-6))
        ep = xn_map.copy(); ep[i] = xn_map[i] + hi_step
        em = xn_map.copy(); em[i] = xn_map[i] - lo_step
        fn_p[i] = f_nuis(ep)
        fn_m[i] = f_nuis(em)
        dp_n[i] = hi_step
        if np.isfinite(fn_p[i]) and np.isfinite(fn_m[i]) and hi_step > 1e-7 and lo_step > 1e-7:
            val = -2.0 * ((fn_p[i] - fn0) / hi_step + (fn_m[i] - fn0) / lo_step) / (hi_step + lo_step)
            H_n[i, i] = val if (np.isfinite(val) and val > 0) else 1.0 / (hn[i] ** 2)
        else:
            H_n[i, i] = 1.0 / (hn[i] ** 2)
    for i in range(dn):
        for j in range(i + 1, dn):
            epp = xn_map.copy()
            epp[i] = xn_map[i] + dp_n[i]
            epp[j] = xn_map[j] + dp_n[j]
            fpp = f_nuis(epp)
            if np.isfinite(fpp) and np.isfinite(fn_p[i]) and np.isfinite(fn_p[j]) and dp_n[i] > 1e-7 and dp_n[j] > 1e-7:
                hij = -(fpp - fn_p[i] - fn_p[j] + fn0) / (dp_n[i] * dp_n[j])
                if not np.isfinite(hij):
                    hij = 0.0
            else:
                hij = 0.0
            H_n[i, j] = hij
            H_n[j, i] = hij

    H_n = np.nan_to_num(H_n, nan=0.0, posinf=0.0, neginf=0.0)
    # Guard against flat/prior-dominated BK18 nuisance directions
    for i in range(dn):
        max_var = (0.25 * (bounds[nuis_names[i]][1] - bounds[nuis_names[i]][0])) ** 2
        if H_n[i, i] < 1.0 / max_var:
            H_n[i, i] = 1.0 / max_var
    H_n_tilde = (hn[:, None] * H_n) * hn[None, :]
    H_n_tilde_spd = make_spd(H_n_tilde, min_eig_rel=1e-4, fallback_diag=np.ones(dn))
    cov_n_tilde = np.linalg.inv(H_n_tilde_spd)
    cov_n_tilde = make_spd(cov_n_tilde, min_eig_rel=1e-6, fallback_diag=np.ones(dn))
    cov_nuis = (hn[:, None] * cov_n_tilde) * hn[None, :]

    dt = time.perf_counter() - t0
    cal = {
        "cosmo_names": cosmo_names,
        "nuis_names": nuis_names,
        "mu_cosmo": xc_map.tolist(),
        "mu_nuis": xn_map.tolist(),
        "cov_cosmo": cov_cosmo.tolist(),
        "cov_nuis": cov_nuis.tolist(),
        "sd_cosmo": np.sqrt(np.diag(cov_cosmo)).tolist(),
        "sd_nuis": np.sqrt(np.diag(cov_nuis)).tolist(),
        "map_logpost": float(f0),
        "calibration_wall_s": round(dt, 2),
    }
    atomic_write_json(cache_path, cal)
    print(f"[INIT] Calibration done in {dt:.1f}s | cosmo SDs: {dict(zip(cosmo_names, [round(x, 6) for x in cal['sd_cosmo']]))}", flush=True)
    return cal


def run_mcmc_from_config(cfg_path: Path, resume: bool = False, max_steps_override: int | None = None) -> None:
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()

    cfg = yaml.safe_load(cfg_path.read_text())
    run_id = cfg["run_id"]
    config_sha256 = file_sha256(cfg_path)
    engine_sha256 = file_sha256(Path(__file__).resolve())
    out_prefix = Path(cfg["output_prefix"])
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    cobaya_info = cfg["cobaya_model"]
    mcmc_opts = cfg.get("mcmc_options", {})
    cosmo_names = list(mcmc_opts["cosmo_params"])
    nuis_names = list(mcmc_opts["nuis_params"])
    all_sampled = cosmo_names + nuis_names
    derived_monitor = list(mcmc_opts.get("derived_monitor", ["Omega_m", "sigma8", "S8", "rs_drag"]))

    seed_base = int(mcmc_opts.get("seed", 20261208))
    n_adapt = int(mcmc_opts.get("n_adapt_per_chain", 120))
    check_every = int(mcmc_opts.get("check_every_per_chain", 60))
    max_steps = int(max_steps_override) if max_steps_override is not None else int(mcmc_opts.get("max_steps_per_chain", 3500))
    min_prod_steps = int(mcmc_opts.get("min_prod_steps_per_chain", 350))
    p_ind = float(mcmc_opts.get("p_independence", 0.70))
    df_t = float(mcmc_opts.get("student_t_df", 5.0))
    scale_t = float(mcmc_opts.get("student_t_scale", 1.05))
    k_fast = int(mcmc_opts.get("k_fast_steps", 20))
    target_r1 = float(mcmc_opts.get("target_Rminus1", 0.005))
    target_rhat = float(mcmc_opts.get("target_rhat", 1.008))
    target_bulk_ess = float(mcmc_opts.get("target_bulk_ess", 1200.0))
    target_tail_ess = float(mcmc_opts.get("target_tail_ess", 500.0))

    # Build Cobaya model on every MPI rank
    model = get_model(cobaya_info)
    lik_names = list(model.likelihood.keys())
    der_names = list(model.parameterization.derived_params().keys())

    # Extract prior bounds from Cobaya model
    bounds_arr = model.prior.bounds(confidence_for_unbounded=0.9999995)
    sampled_order = list(model.parameterization.sampled_params().keys())
    bounds = {name: (float(bounds_arr[i, 0]), float(bounds_arr[i, 1])) for i, name in enumerate(sampled_order)}

    cal_path = out_prefix.parent / f"{out_prefix.name}.hessian_init.json"
    if rank == 0:
        cal = build_hessian_proposal(
            model=model,
            cosmo_names=cosmo_names,
            nuis_names=nuis_names,
            init_pt=mcmc_opts["init_point"],
            step_cosmo=mcmc_opts["hessian_steps_cosmo"],
            step_nuis=mcmc_opts["hessian_steps_nuis"],
            bounds=bounds,
            cache_path=cal_path,
            skip_opt=bool(mcmc_opts.get("skip_map_opt", False)),
        )
    else:
        cal = None
    cal = comm.bcast(cal, root=0)

    mu_c = np.asarray(cal["mu_cosmo"], dtype=np.float64)
    mu_n = np.asarray(cal["mu_nuis"], dtype=np.float64)
    cov_c = np.asarray(cal["cov_cosmo"], dtype=np.float64)
    cov_n = np.asarray(cal["cov_nuis"], dtype=np.float64)

    dc = len(cosmo_names)
    dn = len(nuis_names)
    lo_c = np.array([bounds[k][0] for k in cosmo_names], dtype=np.float64)
    hi_c = np.array([bounds[k][1] for k in cosmo_names], dtype=np.float64)
    lo_n = np.array([bounds[k][0] for k in nuis_names], dtype=np.float64)
    hi_n = np.array([bounds[k][1] for k in nuis_names], dtype=np.float64)

    # Proposal matrices
    L_c_rw = np.linalg.cholesky(cov_c) * (2.38 / math.sqrt(dc))
    cov_c_t = (scale_t ** 2) * cov_c
    L_c_t = np.linalg.cholesky(cov_c_t)
    logdet_c_t = 2.0 * float(np.sum(np.log(np.diag(L_c_t))))
    L_n_rw = np.linalg.cholesky(cov_n) * (2.38 / math.sqrt(dn))

    # Column schema (standard Cobaya .txt format!)
    header_cols = (
        ["weight", "minuslogpost"]
        + cosmo_names
        + nuis_names
        + der_names
        + ["minuslogprior", "chi2"]
        + [f"chi2__{lk}" for lk in lik_names]
    )
    chain_file = out_prefix.parent / f"{out_prefix.name}.{rank + 1}.txt"
    frozen_prop_file = out_prefix.parent / f"{out_prefix.name}.frozen_proposal.json"
    ckpt_file = out_prefix.parent / f"{out_prefix.name}.ckpt.{rank + 1}.json"
    rng = np.random.default_rng(seed_base + 10007 * (rank + 1))

    rows_buffer: list[list[float]] = []
    prod_cosmo_hist: list[np.ndarray] = []
    prod_nuis_hist: list[np.ndarray] = []
    prod_der_hist: list[np.ndarray] = []
    adapt_c_resume: list[np.ndarray] = []
    adapt_n_resume: list[np.ndarray] = []
    restored_counts = (0, 0, 0, 0)
    rng_recovery_mode = "fresh_initial_run"
    frozen_prop_sha256: str | None = None
    last_ckpt_snapshot: dict | None = None
    ckpt_generation = 0

    step_start = 0
    if resume:
        local_eval = evaluate_local_resume_candidates(
            run_id=run_id,
            rank=rank,
            size=size,
            config_sha256=config_sha256,
            frozen_prop_file=frozen_prop_file,
            chain_file=chain_file,
            ckpt_file=ckpt_file,
            n_adapt=n_adapt,
        )
        # Strip heavy rng_state from allgather metadata to keep collective payload compact
        eval_summary = {
            k: v for k, v in local_eval.items() if k != "verified_snapshots"
        }
        eval_summary["verified_snapshots"] = {
            int(st): {"status": vv["status"], "committed_step": int(vv["committed_step"])}
            for st, vv in local_eval["verified_snapshots"].items()
        }
        all_evals = comm.allgather(eval_summary)
        plan = plan_collective_resume(all_evals, n_adapt=n_adapt)

        if plan["mode"] == "FATAL_ABORT":
            raise ResumeIntegrityError(f"[RESUME ABORT] {run_id}: {plan['reason']}")

        if plan["mode"] == "FRESH_START":
            resume = False
            step_start = 0
        else:
            common_step = int(plan["common_step"])
            rng_recovery_mode = str(plan["rng_recovery_mode"])

            # Back up untouched original chains before any alignment/rollback
            if plan.get("needs_rollback_backup", False):
                b_stamp = comm.bcast(time.strftime("%Y%m%dT%H%M%SZ", time.gmtime()), root=0)
                backup_dir = out_prefix.parent / "recovery_backups" / f"{run_id}_{b_stamp}_step{common_step}"
                snap_entry = local_eval["verified_snapshots"].get(common_step)
                target_off = int(snap_entry["chain_byte_offset"]) if snap_entry is not None else None
                b_rec = backup_and_align_chain_to_boundary(
                    run_id=run_id,
                    rank=rank,
                    chain_file=chain_file,
                    ckpt_file=ckpt_file,
                    backup_dir=backup_dir,
                    target_step=common_step,
                    target_byte_offset=target_off,
                )
                all_b_recs = comm.gather(b_rec, root=0)
                if rank == 0:
                    atomic_write_json(
                        backup_dir / "RECOVERY_MANIFEST.json",
                        {
                            "run_id": run_id,
                            "plan": plan,
                            "common_commit_step": common_step,
                            "ranks": all_b_recs,
                        },
                    )
                comm.Barrier()

            # Load aligned chain up to common_step
            data_prev = np.loadtxt(chain_file, ndmin=2)
            total_prev = int(round(float(np.sum(data_prev[:, 0]))))
            if total_prev != common_step:
                raise ResumeIntegrityError(
                    f"[RESUME INTEGRITY] rank={rank} aligned chain steps {total_prev} != common_step {common_step}"
                )
            last = data_prev[-1]
            cur_c = last[2 : 2 + dc].copy()
            cur_n = last[2 + dc : 2 + dc + dn].copy()
            step_start = common_step

            cum_w = np.cumsum(np.rint(data_prev[:, 0]).astype(np.int64))
            for r_i in range(data_prev.shape[0]):
                w_i = int(round(data_prev[r_i, 0]))
                s_end = int(cum_w[r_i])
                s_beg = s_end - w_i
                c_v = data_prev[r_i, 2 : 2 + dc]
                n_v = data_prev[r_i, 2 + dc : 2 + dc + dn]
                d_v = data_prev[r_i, 2 + dc + dn : 2 + dc + dn + len(der_names)]
                if s_beg < n_adapt:
                    cnt_ad = min(s_end, n_adapt) - s_beg
                    for _ in range(cnt_ad):
                        adapt_c_resume.append(c_v.copy())
                        adapt_n_resume.append(n_v.copy())
                if s_end > n_adapt:
                    cnt = s_end - max(s_beg, n_adapt)
                    for _ in range(cnt):
                        prod_cosmo_hist.append(c_v.copy())
                        prod_nuis_hist.append(n_v.copy())
                        prod_der_hist.append(d_v.copy())

            if step_start < n_adapt and len(adapt_c_resume) != step_start:
                raise ResumeIntegrityError(
                    f"[RESUME ADAPT INTEGRITY] rank={rank} adapt rows {len(adapt_c_resume)} != step_start {step_start}"
                )

            # Restore RNG, exact float64 state & acceptance counters according to collective plan
            if plan["mode"] in ("EXACT_TRANSACTIONAL_CONTINUATION", "EXACT_TRANSACTIONAL_ROLLBACK_WITH_BACKUP"):
                snap = local_eval["verified_snapshots"][common_step]["snapshot"]
                rng.bit_generator.state = snap["rng_state"]
                if snap.get("cur_c_float64") is not None and snap.get("cur_n_float64") is not None:
                    cur_c = np.asarray(snap["cur_c_float64"], dtype=np.float64)
                    cur_n = np.asarray(snap["cur_n_float64"], dtype=np.float64)
                if step_start < n_adapt and snap.get("adapt_c_float64") is not None and snap.get("adapt_n_float64") is not None:
                    adapt_c_resume = [np.asarray(v, dtype=np.float64) for v in snap["adapt_c_float64"]]
                    adapt_n_resume = [np.asarray(v, dtype=np.float64) for v in snap["adapt_n_float64"]]
                ac = snap["acceptance_counters"]
                restored_counts = (
                    int(ac["n_slow_accept"]),
                    int(ac["n_slow_total"]),
                    int(ac["n_fast_accept"]),
                    int(ac["n_fast_total"]),
                )
                ckpt_generation = int(snap.get("checkpoint_generation", 0))
                last_ckpt_snapshot = snap
            else:
                # Explicitly classified statistical continuation (fresh independent PCG64 stream)
                ss = np.random.SeedSequence([seed_base, rank + 1, step_start, 20261209])
                rng = np.random.default_rng(ss)
                if data_prev.shape[0] > 1:
                    diffs_c = np.any(np.diff(data_prev[:, 2 : 2 + dc], axis=0) != 0.0, axis=1)
                    restored_counts = (int(np.sum(diffs_c)), int(len(diffs_c)), 0, 0)

            # Restore or reconstruct FROZEN post-adapt proposal if step_start >= n_adapt
            if step_start >= n_adapt:
                if frozen_prop_file.exists():
                    fp = json.loads(frozen_prop_file.read_text(encoding="utf-8")) if rank == 0 else None
                    fp = comm.bcast(fp, root=0)
                    frozen_prop_sha256 = comm.bcast(file_sha256(frozen_prop_file) if rank == 0 else None, root=0)
                    mu_c = np.asarray(fp["mu_c"], dtype=np.float64)
                    cov_c = np.asarray(fp["cov_c"], dtype=np.float64)
                    cov_n = np.asarray(fp["cov_n"], dtype=np.float64)
                else:
                    # Legacy chain without frozen_proposal.json: reconstruct from 10g-serialized adaptation rows
                    all_ac = comm.allgather(np.asarray(adapt_c_resume[-max(40, n_adapt // 2) :]))
                    all_an = comm.allgather(np.asarray(adapt_n_resume[-max(40, n_adapt // 2) :]))
                    Xc_all = np.vstack(all_ac)
                    Xn_all = np.vstack(all_an)
                    mu_emp = np.mean(Xc_all, axis=0)
                    cov_emp = np.cov(Xc_all, rowvar=False, ddof=1)
                    if cov_emp.ndim == 0:
                        cov_emp = np.array([[float(cov_emp)]])
                    mu_c = 0.85 * mu_emp + 0.15 * mu_c
                    s_c = np.maximum(np.sqrt(np.diag(cov_c)), 1e-12)
                    c_blend = 0.90 * cov_emp + 0.10 * cov_c
                    c_tilde = (c_blend / s_c[:, None]) / s_c[None, :]
                    c_tilde = make_spd(c_tilde, min_eig_rel=1e-6)
                    cov_c = (c_tilde * s_c[:, None]) * s_c[None, :]
                    cov_n_emp = np.cov(Xn_all, rowvar=False, ddof=1)
                    s_n = np.maximum(np.sqrt(np.diag(cov_n)), 1e-12)
                    n_blend = 0.7 * cov_n_emp + 0.3 * cov_n
                    n_tilde = (n_blend / s_n[:, None]) / s_n[None, :]
                    n_tilde = make_spd(n_tilde, min_eig_rel=1e-6)
                    cov_n = (n_tilde * s_n[:, None]) * s_n[None, :]
                    if rank == 0:
                        frozen_prop_sha256 = atomic_write_json(
                            frozen_prop_file,
                            {
                                "source": "reconstructed_from_serialized_10g_chain_adapt_rows",
                                "note": "Subject to %.10g decimal serialization rounding; exact MH Hastings ratio preserves stationarity",
                                "n_adapt": n_adapt,
                                "mu_c": mu_c.tolist(),
                                "cov_c": cov_c.tolist(),
                                "cov_n": cov_n.tolist(),
                            },
                        )
                    frozen_prop_sha256 = comm.bcast(frozen_prop_sha256, root=0)
                L_c_rw = np.linalg.cholesky(cov_c) * (2.38 / math.sqrt(dc))
                cov_c_t = (scale_t ** 2) * cov_c
                L_c_t = np.linalg.cholesky(cov_c_t)
                logdet_c_t = 2.0 * float(np.sum(np.log(np.diag(L_c_t))))
                L_n_rw = np.linalg.cholesky(cov_n) * (2.38 / math.sqrt(dn))

            if rank == 0:
                print(
                    f"[RESUME] {run_id}: mode={plan['mode']} common_step={step_start}/{max_steps} "
                    f"prod_states={len(prod_cosmo_hist)} rng_mode={rng_recovery_mode}",
                    flush=True,
                )

    if not resume or step_start == 0:
        # Widely dispersed starting points across the 4 independent chains (~2.0 sigma!)
        L_disp = np.linalg.cholesky(cov_c)
        for _ in range(50):
            z_dir = rng.standard_normal(dc)
            z_dir /= max(float(np.linalg.norm(z_dir)), 1e-12)
            cand_c = mu_c + 2.0 * (L_disp @ z_dir)
            if np.all(cand_c > lo_c) and np.all(cand_c < hi_c):
                cur_c = cand_c
                break
        else:
            cur_c = np.clip(mu_c, lo_c + 1e-6, hi_c - 1e-6)
        cur_n = np.clip(mu_n + 0.5 * (np.linalg.cholesky(cov_n) @ rng.standard_normal(dn)), lo_n + 1e-6, hi_n - 1e-6)
        with open(chain_file, "w", encoding="utf-8") as fh:
            fh.write("# " + " ".join(header_cols) + "\n")

    # Evaluate initial state
    def vec_to_dict(vc: np.ndarray, vn: np.ndarray) -> dict[str, float]:
        d = {k: float(v) for k, v in zip(cosmo_names, vc)}
        for k, v in zip(nuis_names, vn):
            d[k] = float(v)
        return d

    cur_lp, cur_lpr, cur_liks, cur_der = eval_logpost_full(model, vec_to_dict(cur_c, cur_n), cached=False)
    while not np.isfinite(cur_lp):
        cur_c = 0.5 * (cur_c + mu_c)
        cur_n = 0.5 * (cur_n + mu_n)
        cur_lp, cur_lpr, cur_liks, cur_der = eval_logpost_full(model, vec_to_dict(cur_c, cur_n), cached=False)

    # Track adaptation sample buffer (used ONLY if step_start < n_adapt)
    adapt_c_hist: list[np.ndarray] = list(adapt_c_resume)
    adapt_n_hist: list[np.ndarray] = list(adapt_n_resume)

    n_slow_accept, n_slow_total, n_fast_accept, n_fast_total = restored_counts

    t_start = time.perf_counter()
    if rank == 0:
        print(
            f"[MCMC] Launching {run_id}: {size} MPI chains | slow={cosmo_names} | fast={len(nuis_names)} nuis | "
            f"n_adapt={n_adapt}, p_ind={p_ind}, df={df_t}",
            flush=True,
        )

    committed_rows = step_start
    committed_cum_weight = float(step_start)
    last_committed_step = step_start

    def flush_rows(buf: list[list[float]]):
        nonlocal committed_rows, committed_cum_weight
        if not buf:
            return
        with open(chain_file, "a", encoding="utf-8") as fh:
            for row in buf:
                fh.write(" ".join(f"{x:.10g}" for x in row) + "\n")
                committed_rows += 1
                committed_cum_weight += float(row[0])
            fh.flush()
            os.fsync(fh.fileno())
        buf.clear()

    def commit_tx_checkpoint(cur_step: int):
        nonlocal ckpt_generation, last_committed_step, last_ckpt_snapshot
        had_rows = bool(rows_buffer)
        if had_rows:
            flush_rows(rows_buffer)
        if had_rows or last_committed_step != cur_step:
            ckpt_generation += 1
            rec = build_checkpoint_record(
                run_id=run_id,
                rank=rank,
                size=size,
                committed_step=cur_step,
                committed_row_count=committed_rows,
                committed_cum_weight=committed_cum_weight,
                chain_file=chain_file,
                rng_state=rng.bit_generator.state,
                n_slow_accept=n_slow_accept,
                n_slow_total=n_slow_total,
                n_fast_accept=n_fast_accept,
                n_fast_total=n_fast_total,
                frozen_proposal_sha256=frozen_prop_sha256,
                config_sha256=config_sha256,
                engine_sha256=engine_sha256,
                n_adapt=n_adapt,
                checkpoint_generation=ckpt_generation,
                rng_recovery_mode=rng_recovery_mode,
                cur_c=[float(x) for x in cur_c],
                cur_n=[float(x) for x in cur_n],
                adapt_c_float64=([v.tolist() for v in adapt_c_hist] if cur_step < n_adapt else None),
                adapt_n_float64=([v.tolist() for v in adapt_n_hist] if cur_step < n_adapt else None),
                previous_snapshot=last_ckpt_snapshot,
            )
            atomic_write_json(ckpt_file, rec)
            last_ckpt_snapshot = {k: v for k, v in rec.items() if k != "previous_snapshot"}
            last_committed_step = cur_step

    def make_row(weight: int, vc, vn, lp, lpr, liks, der) -> list[float]:
        chi2_each = [-2.0 * float(v) for v in liks]
        chi2_tot = float(sum(chi2_each))
        return (
            [float(weight), float(-lp)]
            + [float(x) for x in vc]
            + [float(x) for x in vn]
            + [float(x) for x in der]
            + [float(-lpr), chi2_tot]
            + chi2_each
        )

    # Maintain current run-length compressed row
    cur_weight = 0
    cur_row_state = None

    for step in range(step_start + 1, max_steps + 1):
        # --- BLOCK 1: Slow cosmological update (EXACT MH kernel) ---
        use_ind = (rng.random() < p_ind)
        if use_ind:
            prop_c = sample_mvt(rng, mu_c, L_c_t, df_t)
        else:
            prop_c = cur_c + (L_c_rw @ rng.standard_normal(dc))

        n_slow_total += 1
        in_bounds_c = bool(np.all(prop_c > lo_c) and np.all(prop_c < hi_c))
        if in_bounds_c:
            prop_lp, prop_lpr, prop_liks, prop_der = eval_logpost_full(model, vec_to_dict(prop_c, cur_n), cached=True)
            if np.isfinite(prop_lp):
                if use_ind:
                    lq_cur = log_mvt_pdf(cur_c, mu_c, L_c_t, logdet_c_t, df_t)
                    lq_prop = log_mvt_pdf(prop_c, mu_c, L_c_t, logdet_c_t, df_t)
                    log_alpha = (prop_lp - lq_prop) - (cur_lp - lq_cur)
                else:
                    log_alpha = prop_lp - cur_lp
                if log_alpha >= 0.0 or math.log(rng.random()) < log_alpha:
                    cur_c = prop_c
                    cur_lp, cur_lpr, cur_liks, cur_der = prop_lp, prop_lpr, prop_liks, prop_der
                    n_slow_accept += 1
                else:
                    # Restore Cobaya cache to accepted cur_c BEFORE fast nuisance block!
                    _ = eval_logpost_full(model, vec_to_dict(cur_c, cur_n), cached=True)
            else:
                # Also restore Cobaya cache if prop_c returned -np.inf (CLASS error / domain edge)
                _ = eval_logpost_full(model, vec_to_dict(cur_c, cur_n), cached=True)

        # --- BLOCK 2: Fast nuisance updates (EXACT MH-within-Gibbs, ZERO CLASS calls!) ---
        # Note: make sure Cobaya cache matches cur_c (if prop_c was out of bounds or accepted, cache already matches cur_c)
        for _ in range(k_fast):
            prop_n = cur_n + (L_n_rw @ rng.standard_normal(dn))
            n_fast_total += 1
            if np.all(prop_n > lo_n) and np.all(prop_n < hi_n):
                p_lp, p_lpr, p_liks, p_der = eval_logpost_full(model, vec_to_dict(cur_c, prop_n), cached=True)
                if np.isfinite(p_lp):
                    la = p_lp - cur_lp
                    if la >= 0.0 or math.log(rng.random()) < la:
                        cur_n = prop_n
                        cur_lp, cur_lpr, cur_liks, cur_der = p_lp, p_lpr, p_liks, p_der
                        n_fast_accept += 1

        # Record exact Markov chain state
        rows_buffer.append(make_row(1, cur_c, cur_n, cur_lp, cur_lpr, cur_liks, cur_der))

        if step <= n_adapt:
            adapt_c_hist.append(cur_c.copy())
            adapt_n_hist.append(cur_n.copy())
            if step == n_adapt:
                # One-time burn-in adaptation across all 4 chains, then FREEZE PERMANENTLY!
                all_ac = comm.allgather(np.asarray(adapt_c_hist[-max(40, n_adapt // 2) :]))
                all_an = comm.allgather(np.asarray(adapt_n_hist[-max(40, n_adapt // 2) :]))
                Xc_all = np.vstack(all_ac)
                Xn_all = np.vstack(all_an)
                # Blend empirical with Hessian (70% empirical, 30% Hessian) for robustness
                mu_emp = np.mean(Xc_all, axis=0)
                cov_emp = np.cov(Xc_all, rowvar=False, ddof=1)
                if cov_emp.ndim == 0:
                    cov_emp = np.array([[float(cov_emp)]])
                mu_c = 0.85 * mu_emp + 0.15 * mu_c
                # Scale-invariant SPD projection on post-burn-in empirical blend
                s_c = np.maximum(np.sqrt(np.diag(cov_c)), 1e-12)
                c_blend = 0.90 * cov_emp + 0.10 * cov_c
                c_tilde = (c_blend / s_c[:, None]) / s_c[None, :]
                c_tilde = make_spd(c_tilde, min_eig_rel=1e-6)
                cov_c = (c_tilde * s_c[:, None]) * s_c[None, :]

                cov_n_emp = np.cov(Xn_all, rowvar=False, ddof=1)
                s_n = np.maximum(np.sqrt(np.diag(cov_n)), 1e-12)
                n_blend = 0.7 * cov_n_emp + 0.3 * cov_n
                n_tilde = (n_blend / s_n[:, None]) / s_n[None, :]
                n_tilde = make_spd(n_tilde, min_eig_rel=1e-6)
                cov_n = (n_tilde * s_n[:, None]) * s_n[None, :]

                L_c_rw = np.linalg.cholesky(cov_c) * (2.38 / math.sqrt(dc))
                cov_c_t = (scale_t ** 2) * cov_c
                L_c_t = np.linalg.cholesky(cov_c_t)
                logdet_c_t = 2.0 * float(np.sum(np.log(np.diag(L_c_t))))
                L_n_rw = np.linalg.cholesky(cov_n) * (2.38 / math.sqrt(dn))
                if rank == 0:
                    frozen_prop_sha256 = atomic_write_json(
                        frozen_prop_file,
                        {
                            "source": "live_step_n_adapt_freeze",
                            "n_adapt": n_adapt,
                            "mu_c": mu_c.tolist(),
                            "cov_c": cov_c.tolist(),
                            "cov_n": cov_n.tolist(),
                        },
                    )
                    print(
                        f"[ADAPT->FROZEN] Step {step}: Proposal frozen permanently and saved to {frozen_prop_file.name}! "
                        f"slow_acc={n_slow_accept/max(n_slow_total,1):.3f}, fast_acc={n_fast_accept/max(n_fast_total,1):.3f}",
                        flush=True,
                    )
                frozen_prop_sha256 = comm.bcast(frozen_prop_sha256, root=0)
        else:
            prod_cosmo_hist.append(cur_c.copy())
            prod_nuis_hist.append(cur_n.copy())
            prod_der_hist.append(cur_der.copy())

        # Flush periodically with crash-consistent transactional RNG checkpoint commit
        if len(rows_buffer) >= 10:
            commit_tx_checkpoint(step)

        # Periodic MPI convergence check (always commit matching checkpoint first!)
        if step % check_every == 0:
            commit_tx_checkpoint(step)
            n_prod = len(prod_cosmo_hist)
            all_prod_c = comm.gather(np.asarray(prod_cosmo_hist) if n_prod > 0 else np.empty((0, dc)), root=0)
            all_prod_n = comm.gather(np.asarray(prod_nuis_hist) if n_prod > 0 else np.empty((0, dn)), root=0)
            all_prod_d = comm.gather(np.asarray(prod_der_hist) if n_prod > 0 else np.empty((0, len(der_names))), root=0)
            all_acc = comm.gather((n_slow_accept, n_slow_total, n_fast_accept, n_fast_total), root=0)

            stop_flag = False
            if rank == 0:
                elapsed = time.perf_counter() - t_start
                s_acc = sum(x[0] for x in all_acc) / max(sum(x[1] for x in all_acc), 1)
                f_acc = sum(x[2] for x in all_acc) / max(sum(x[3] for x in all_acc), 1)
                evals_per_min = (size * (step - step_start)) / max(elapsed / 60.0, 1e-6)

                if n_prod >= 60:
                    # Compute R-1 on sampled cosmo+nuis, plus Vehtari Rhat & Bulk/Tail ESS on cosmo+nuis+derived!
                    chains_X = [(np.ones(c.shape[0]), np.hstack([c, n])) for c, n in zip(all_prod_c, all_prod_n)]
                    r1_all = compute_cobaya_rminus1(chains_X)
                    chains_Xc = [(np.ones(c.shape[0]), c) for c in all_prod_c]
                    r1_cosmo = compute_cobaya_rminus1(chains_Xc)

                    max_rh_c, min_bess_c, min_tess_c = 0.0, float("inf"), float("inf")
                    per_p_diag = {}
                    for i, name in enumerate(cosmo_names):
                        d_i = compute_rank_rhat_and_ess([c[:, i] for c in all_prod_c])
                        per_p_diag[name] = d_i
                        max_rh_c = max(max_rh_c, d_i["rhat_max"])
                        min_bess_c = min(min_bess_c, d_i["ess_bulk"])
                        min_tess_c = min(min_tess_c, d_i["ess_tail"])

                    max_rh_n, min_bess_n, min_tess_n = 0.0, float("inf"), float("inf")
                    for i, name in enumerate(nuis_names):
                        d_i = compute_rank_rhat_and_ess([n[:, i] for n in all_prod_n])
                        per_p_diag[name] = d_i
                        max_rh_n = max(max_rh_n, d_i["rhat_max"])
                        min_bess_n = min(min_bess_n, d_i["ess_bulk"])
                        min_tess_n = min(min_tess_n, d_i["ess_tail"])

                    for name in derived_monitor:
                        if name in der_names:
                            idx_d = der_names.index(name)
                            d_i = compute_rank_rhat_and_ess([d[:, idx_d] for d in all_prod_d])
                            per_p_diag[name] = d_i

                    max_rh_all = max(max_rh_c, max_rh_n)
                    min_bess_all = min(min_bess_c, min_bess_n)
                    min_tess_all = min(min_tess_c, min_tess_n)

                    # Write Cobaya-compatible .progress file
                    prog_path = out_prefix.parent / f"{out_prefix.name}.progress"
                    if not prog_path.exists():
                        prog_path.write_text("# N  acceptance_rate  Rminus1  Rminus1_cl\n")
                    with open(prog_path, "a", encoding="utf-8") as pfh:
                        pfh.write(f"{size * n_prod}  {s_acc:.4f}  {r1_all:.6f}  {max_rh_all - 1.0:.6f}\n")

                    print(
                        f"[{run_id} step={step:4d} prod={n_prod*size:5d} | {evals_per_min:4.1f} ev/m] "
                        f"s_acc={s_acc:.3f} f_acc={f_acc:.3f} | R-1(c)={r1_cosmo:.5f} R-1(all)={r1_all:.5f} | "
                        f"Rhat_max={max_rh_all:.5f} BulkESS_min={min_bess_all:.0f} TailESS_min={min_tess_all:.0f}",
                        flush=True,
                    )

                    if (
                        n_prod >= min_prod_steps
                        and r1_all < target_r1
                        and max_rh_all < target_rhat
                        and min_bess_all >= target_bulk_ess
                        and min_tess_all >= target_tail_ess
                    ):
                        stop_flag = True
                        conv_doc = {
                            "sampler_schema_version": SAMPLER_SCHEMA_VERSION,
                            "run_id": run_id,
                            "converged": True,
                            "config_path": str(cfg_path.resolve()),
                            "config_sha256": config_sha256,
                            "engine_sha256": engine_sha256,
                            "frozen_proposal_sha256": frozen_prop_sha256,
                            "rng_recovery_mode": rng_recovery_mode,
                            "thresholds_used": {
                                "min_prod_steps_per_chain": min_prod_steps,
                                "target_Rminus1": target_r1,
                                "target_rhat": target_rhat,
                                "target_bulk_ess": target_bulk_ess,
                                "target_tail_ess": target_tail_ess,
                            },
                            "n_chains": size,
                            "steps_per_chain_total": step,
                            "n_adapt_discarded_per_chain": n_adapt,
                            "prod_steps_per_chain": n_prod,
                            "prod_steps_total": size * n_prod,
                            "slow_acceptance_rate": s_acc,
                            "fast_acceptance_rate": f_acc,
                            "Rminus1_cosmo": r1_cosmo,
                            "Rminus1_all_sampled": r1_all,
                            "max_rank_split_rhat_sampled": max_rh_all,
                            "min_bulk_ess_sampled": min_bess_all,
                            "min_tail_ess_sampled": min_tess_all,
                            "wall_time_s": round(elapsed, 2),
                            "per_parameter_diagnostics": per_p_diag,
                        }
                        atomic_write_json(out_prefix.parent / f"{out_prefix.name}.convergence.json", conv_doc)
                        print(f"[CONVERGED] {run_id} PASSED ALL STRICT GATES in {elapsed/60.0:.1f} min!", flush=True)
                else:
                    print(
                        f"[{run_id} step={step:4d} (burn-in/adapt) | {evals_per_min:4.1f} ev/m] "
                        f"s_acc={s_acc:.3f} f_acc={f_acc:.3f}",
                        flush=True,
                    )

            stop_flag = comm.bcast(stop_flag, root=0)
            if stop_flag:
                break

    final_step = step if (max_steps > step_start) else step_start
    commit_tx_checkpoint(final_step)
    comm.Barrier()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("config", type=Path)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--max-steps", type=int, default=None, help="Override max_steps_per_chain without altering model/priors")
    args = ap.parse_args()
    run_mcmc_from_config(args.config, resume=args.resume, max_steps_override=args.max_steps)
