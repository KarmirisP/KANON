#!/usr/bin/env python3
"""
Strict Bayesian MCMC Convergence Diagnostics (Vehtari et al. 2021).

Computes for multi-chain Cobaya weighted chains:
  - Rank-normalized split-Rhat (bulk and folded/tail)
  - Multiplicity-weighted Bulk-ESS and Tail-ESS (5% and 95% quantiles)
  - Gelman-Rubin multivariate R-1 (Cobaya covariance-of-means / mean-of-covariances)
  - Posterior summary statistics (mean, sd, median, 68% & 95% credible intervals, MCSE)
  - Acceptance rate & total/effective sample counts

All calculations respect Cobaya sample weights (multiplicities) by exact expansion
of integer Metropolis-Hastings multiplicities into the underlying Markov chain state
sequence before rank normalization and FFT split-chain autocorrelation (Geyer's initial
monotone sequence estimator).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import norm


def load_cobaya_chain_files(chain_prefix: Path) -> list[tuple[list[str], np.ndarray]]:
    """Load all `<prefix>.<id>.txt` chain files sorted by chain index."""
    parent = chain_prefix.parent
    stem = chain_prefix.name
    files = sorted(
        parent.glob(f"{stem}.*.txt"),
        key=lambda p: int(p.name.split(".")[-2]) if p.name.split(".")[-2].isdigit() else 999,
    )
    chains = []
    for f in files:
        with open(f, "r", encoding="utf-8") as fh:
            header_line = fh.readline().strip()
        if not header_line.startswith("#"):
            continue
        cols = header_line.lstrip("#").split()
        try:
            data = np.loadtxt(f, ndmin=2)
        except Exception:
            continue
        if data.size == 0 or data.shape[0] < 10:
            continue
        chains.append((cols, data))
    return chains


def expand_weighted_chain(weights: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Expand integer MH multiplicities into the exact state sequence of the Markov chain."""
    w_int = np.rint(weights).astype(np.int64)
    if np.all(np.abs(weights - w_int) < 1e-6) and np.all(w_int >= 1):
        return np.repeat(values, w_int)
    # Fallback for non-integer weights: scale so min weight >= 1
    scale = 1.0 / max(float(np.min(weights[weights > 0])), 1e-6)
    w_scaled = np.maximum(1, np.rint(weights * scale).astype(np.int64))
    return np.repeat(values, w_scaled)


def _rank_normalize(chains_2d: np.ndarray) -> np.ndarray:
    """Blom inverse-normal rank transformation across all pooled chains (M, N)."""
    M, N = chains_2d.shape
    flat = chains_2d.ravel()
    S = flat.size
    # Average ranks for ties
    order = np.argsort(flat, kind="mergesort")
    ranks = np.empty(S, dtype=np.float64)
    ranks[order] = np.arange(1, S + 1, dtype=np.float64)
    # Handle ties accurately
    sorted_vals = flat[order]
    diff = np.empty(S, dtype=bool)
    diff[0] = True
    diff[1:] = sorted_vals[1:] != sorted_vals[:-1]
    starts = np.flatnonzero(diff)
    ends = np.append(starts[1:], S)
    for s, e in zip(starts, ends):
        if e - s > 1:
            avg_rank = 0.5 * (s + 1 + e)
            ranks[order[s:e]] = avg_rank
    z = norm.ppf((ranks - 0.375) / (S + 0.25))
    return z.reshape(M, N)


def _split_chains(chains_list: list[np.ndarray]) -> np.ndarray:
    """Truncate each chain to common even length and split each in half -> (2*M, N_half)."""
    min_len = min(len(c) for c in chains_list)
    n_half = min_len // 2
    if n_half < 4:
        return np.empty((0, 0), dtype=np.float64)
    split = []
    for c in chains_list:
        c_use = c[-2 * n_half :]
        split.append(c_use[:n_half])
        split.append(c_use[n_half:])
    return np.asarray(split, dtype=np.float64)


def _rhat_classic(chains_2d: np.ndarray) -> float:
    M, N = chains_2d.shape
    if M < 2 or N < 2:
        return float("nan")
    chain_means = np.mean(chains_2d, axis=1)
    chain_vars = np.var(chains_2d, axis=1, ddof=1)
    W = float(np.mean(chain_vars))
    B = float(N * np.var(chain_means, ddof=1))
    if W <= 0.0:
        return 1.0 if B == 0.0 else float("inf")
    var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B
    return float(math.sqrt(max(var_hat / W, 0.0)))


def _autocorr_fft(x: np.ndarray) -> np.ndarray:
    n = len(x)
    x_c = x - np.mean(x)
    var = float(np.dot(x_c, x_c) / n)
    if var <= 0.0:
        out = np.zeros(n, dtype=np.float64)
        out[0] = 1.0
        return out
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(x_c, n=nfft)
    acf = np.fft.irfft(f * np.conjugate(f), n=nfft)[:n]
    acf /= (n * var)
    return acf


def _ess_vehtari(chains_2d: np.ndarray) -> float:
    """Split-chain ESS via Vehtari et al. (2021) eq. (10)-(12) with Geyer IMSE."""
    M, N = chains_2d.shape
    if M < 2 or N < 4:
        return 0.0
    chain_vars = np.var(chains_2d, axis=1, ddof=1)
    W = float(np.mean(chain_vars))
    if W <= 0.0:
        return float(M * N)
    chain_means = np.mean(chains_2d, axis=1)
    B = float(N * np.var(chain_means, ddof=1))
    var_hat = ((N - 1.0) / N) * W + (1.0 / N) * B

    # Mean autocovariance across split chains
    acov_mean = np.zeros(N, dtype=np.float64)
    for m in range(M):
        x = chains_2d[m]
        s2 = float(chain_vars[m])
        if s2 > 0:
            acov_mean += _autocorr_fft(x) * s2
    acov_mean /= M

    rho_hat = 1.0 - (W - acov_mean) / var_hat
    rho_hat[0] = 1.0

    # Geyer's initial positive + monotone sequence on consecutive pairs
    max_pairs = (N - 1) // 2
    P = []
    for t in range(max_pairs):
        p_t = float(rho_hat[2 * t] + rho_hat[2 * t + 1])
        if p_t <= 0.0:
            break
        P.append(p_t)
    if not P:
        tau = 1.0
    else:
        # Enforce monotone non-increasing
        for i in range(1, len(P)):
            if P[i] > P[i - 1]:
                P[i] = P[i - 1]
        tau = -1.0 + 2.0 * sum(P)
        tau = max(tau, 1.0 / math.log10(max(M * N, 10)))
    return float(min(M * N / tau, M * N))


def compute_rank_rhat_and_ess(chains_expanded: list[np.ndarray]) -> dict[str, float]:
    """Compute Vehtari et al. (2021) rank-normalized split-Rhat, Bulk-ESS, and Tail-ESS."""
    split = _split_chains(chains_expanded)
    if split.size == 0:
        return {
            "rhat_bulk": float("nan"),
            "rhat_tail": float("nan"),
            "rhat_max": float("nan"),
            "ess_bulk": 0.0,
            "ess_tail": 0.0,
            "ess_q05": 0.0,
            "ess_q95": 0.0,
        }
    # Bulk rank-normal
    z_bulk = _rank_normalize(split)
    rhat_bulk = _rhat_classic(z_bulk)
    ess_bulk = _ess_vehtari(z_bulk)

    # Folded rank-normal for tail Rhat
    med = float(np.median(split))
    z_folded = _rank_normalize(np.abs(split - med))
    rhat_tail = _rhat_classic(z_folded)

    # Tail ESS: min of indicator ESS at 5% and 95% quantiles
    q05 = float(np.quantile(split, 0.05))
    q95 = float(np.quantile(split, 0.95))
    i05 = (split <= q05).astype(np.float64)
    i95 = (split <= q95).astype(np.float64)
    ess_q05 = _ess_vehtari(i05)
    ess_q95 = _ess_vehtari(i95)
    ess_tail = min(ess_q05, ess_q95)

    return {
        "rhat_bulk": float(rhat_bulk),
        "rhat_tail": float(rhat_tail),
        "rhat_max": float(max(rhat_bulk, rhat_tail)),
        "ess_bulk": float(ess_bulk),
        "ess_tail": float(ess_tail),
        "ess_q05": float(ess_q05),
        "ess_q95": float(ess_q95),
    }


def compute_cobaya_rminus1(chains_raw: list[tuple[np.ndarray, np.ndarray]]) -> float:
    """Compute Cobaya Gelman-Rubin multivariate R-1 from (weights, X_matrix) per chain."""
    if len(chains_raw) < 2:
        return float("nan")
    means = []
    covs = []
    for w, X in chains_raw:
        W_sum = float(np.sum(w))
        if W_sum <= 1:
            return float("nan")
        mu = np.average(X, axis=0, weights=w)
        dx = X - mu
        cov = (dx.T * w) @ dx / max(W_sum - 1.0, 1.0)
        means.append(mu)
        covs.append(cov)
    means = np.asarray(means)
    cov_mean = np.mean(covs, axis=0)
    cov_between = np.cov(means, rowvar=False, ddof=1)
    if cov_mean.ndim == 0:
        cov_mean = np.array([[float(cov_mean)]])
        cov_between = np.array([[float(cov_between)]])
    try:
        # Generalized eigenvalues of cov_between v = lambda cov_mean v
        L = np.linalg.cholesky(cov_mean)
        Linv = np.linalg.inv(L)
        M = Linv @ cov_between @ Linv.T
        eigvals = np.linalg.eigvalsh(0.5 * (M + M.T))
        return float(np.max(eigvals))
    except np.linalg.LinAlgError:
        diag = np.diag(cov_mean)
        diag_b = np.diag(cov_between)
        valid = diag > 0
        if not np.any(valid):
            return float("nan")
        return float(np.max(diag_b[valid] / diag[valid]))


def weighted_quantiles(values: np.ndarray, weights: np.ndarray, probs: list[float]) -> list[float]:
    order = np.argsort(values)
    v = values[order]
    w = weights[order]
    cdf = np.cumsum(w) - 0.5 * w
    cdf /= float(np.sum(w))
    return [float(np.interp(p, cdf, v)) for p in probs]


def analyze_chain_set(
    chain_prefix: Path,
    sampled_params: list[str],
    derived_params: list[str] | None = None,
    burn_in_frac: float = 0.30,
    slow_params: list[str] | None = None,
) -> dict[str, Any]:
    """Full convergence & posterior summary for a multi-chain Cobaya run."""
    loaded = load_cobaya_chain_files(chain_prefix)
    n_chains = len(loaded)
    if n_chains == 0:
        return {"status": "NO_CHAINS", "n_chains": 0}

    cols0 = loaded[0][0]
    col_idx = {c: i for i, c in enumerate(cols0)}

    # Check sampled params present
    present_sampled = [p for p in sampled_params if p in col_idx]
    present_derived = [p for p in (derived_params or []) if p in col_idx]
    all_params = present_sampled + present_derived

    per_chain_counts = []
    per_chain_weights = []
    burn_chains_w = []
    burn_chains_X_sampled = []
    expanded_by_param: dict[str, list[np.ndarray]] = {p: [] for p in all_params}
    pooled_w = []
    pooled_vals: dict[str, list[np.ndarray]] = {p: [] for p in all_params}
    best_minuslogpost = float("inf")
    best_chi2_data = float("inf")
    best_row_dict: dict[str, float] = {}

    chi2_col = col_idx.get("chi2", None)
    mlp_col = col_idx.get("minuslogpost", 1)
    w_col = col_idx.get("weight", 0)

    for cols, data in loaded:
        n_rows = data.shape[0]
        w_all = data[:, w_col]
        per_chain_counts.append(int(n_rows))
        per_chain_weights.append(float(np.sum(w_all)))

        # Track global best sample across full chain
        if chi2_col is not None:
            idx_min = int(np.argmin(data[:, chi2_col]))
            if float(data[idx_min, chi2_col]) < best_chi2_data:
                best_chi2_data = float(data[idx_min, chi2_col])
                best_minuslogpost = float(data[idx_min, mlp_col])
                best_row_dict = {c: float(data[idx_min, i]) for i, c in enumerate(cols)}

        # Post-burn-in slice
        i0 = int(round(burn_in_frac * n_rows))
        if n_rows - i0 < 20:
            continue
        sub = data[i0:]
        w_sub = sub[:, w_col]
        burn_chains_w.append(w_sub)
        if present_sampled:
            X_s = np.column_stack([sub[:, col_idx[p]] for p in present_sampled])
            burn_chains_X_sampled.append((w_sub, X_s))
        pooled_w.append(w_sub)
        for p in all_params:
            v = sub[:, col_idx[p]]
            pooled_vals[p].append(v)
            expanded_by_param[p].append(expand_weighted_chain(w_sub, v))

    # Read Cobaya progress file if present for official R-1
    cobaya_rminus1_reported = None
    prog_file = chain_prefix.parent / f"{chain_prefix.name}.progress"
    if prog_file.exists():
        lines = [ln.strip() for ln in prog_file.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
        if lines:
            parts = lines[-1].split()
            if len(parts) >= 4:
                try:
                    cobaya_rminus1_reported = float(parts[2])
                except ValueError:
                    pass

    rminus1_sampled = compute_cobaya_rminus1(burn_chains_X_sampled) if len(burn_chains_X_sampled) >= 2 else float("nan")

    param_diag: dict[str, Any] = {}
    max_rhat_sampled = 0.0
    min_bulk_ess_sampled = float("inf")
    min_tail_ess_sampled = float("inf")
    max_rhat_all = 0.0
    min_bulk_ess_all = float("inf")
    min_tail_ess_all = float("inf")

    if pooled_w:
        W_all = np.concatenate(pooled_w)
        for p in all_params:
            V_all = np.concatenate(pooled_vals[p])
            mean = float(np.average(V_all, weights=W_all))
            sd = float(math.sqrt(max(float(np.average((V_all - mean) ** 2, weights=W_all)), 0.0)))
            q025, q16, q50, q84, q975 = weighted_quantiles(V_all, W_all, [0.025, 0.158655, 0.50, 0.841345, 0.975])
            conv = compute_rank_rhat_and_ess(expanded_by_param[p]) if len(expanded_by_param[p]) >= 2 else {}
            eb = conv.get("ess_bulk", 0.0)
            et = conv.get("ess_tail", 0.0)
            rh = conv.get("rhat_max", float("nan"))
            mcse_mean = sd / math.sqrt(eb) if eb > 0 else float("nan")
            param_diag[p] = {
                "is_sampled": p in present_sampled,
                "mean": mean,
                "sd": sd,
                "median": q50,
                "q16": q16,
                "q84": q84,
                "q025": q025,
                "q975": q975,
                "err_minus_68": q50 - q16,
                "err_plus_68": q84 - q50,
                "mcse_mean": mcse_mean,
                "mcse_over_sd": (mcse_mean / sd) if (sd > 0 and not math.isnan(mcse_mean)) else float("nan"),
                **conv,
            }
            if not math.isnan(rh):
                max_rhat_all = max(max_rhat_all, rh)
                if p in present_sampled:
                    max_rhat_sampled = max(max_rhat_sampled, rh)
            min_bulk_ess_all = min(min_bulk_ess_all, eb)
            min_tail_ess_all = min(min_tail_ess_all, et)
            if p in present_sampled:
                min_bulk_ess_sampled = min(min_bulk_ess_sampled, eb)
                min_tail_ess_sampled = min(min_tail_ess_sampled, et)

    # Check convergence gates
    r1_eff = cobaya_rminus1_reported if (cobaya_rminus1_reported is not None and not math.isnan(cobaya_rminus1_reported)) else rminus1_sampled
    converged = (
        n_chains >= 4
        and not math.isnan(r1_eff)
        and r1_eff < 0.01
        and max_rhat_sampled < 1.01
        and min_bulk_ess_sampled >= 1000.0
        and min_tail_ess_sampled >= 400.0
    )

    # Distinguish stored iteration count (weight=1 rows) from ACTUAL slow-block proposal acceptance!
    emp_slow_moves = 0
    emp_slow_trials = 0
    slow_check = [p for p in (slow_params if slow_params else present_sampled) if p in col_idx]
    for cols, data in loaded:
        if data.shape[0] > 1 and slow_check:
            X_all = np.column_stack([data[:, col_idx[p]] for p in slow_check])
            moved = np.any(np.diff(X_all, axis=0) != 0.0, axis=1)
            emp_slow_moves += int(np.sum(moved))
            emp_slow_trials += int(len(moved))
    emp_slow_acc = (emp_slow_moves / emp_slow_trials) if emp_slow_trials > 0 else 0.0

    reported_slow_acc = None
    if prog_file.exists():
        lines = [ln.strip() for ln in prog_file.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
        if lines:
            parts = lines[-1].split()
            if len(parts) >= 2:
                try:
                    reported_slow_acc = float(parts[1])
                except ValueError:
                    pass

    total_stored_rows = sum(per_chain_counts)
    total_steps = sum(per_chain_weights)
    row_to_weight_ratio = (total_stored_rows / total_steps) if total_steps > 0 else 0.0
    true_slow_acc = reported_slow_acc if reported_slow_acc is not None else emp_slow_acc

    return {
        "chain_prefix": str(chain_prefix),
        "n_chains": n_chains,
        "per_chain_stored_rows": per_chain_counts,
        "per_chain_accepted": per_chain_counts,
        "per_chain_total_steps": per_chain_weights,
        "total_stored_iterations": int(total_stored_rows),
        "total_accepted_samples": int(total_stored_rows),
        "total_mcmc_steps": float(total_steps),
        "row_to_weight_ratio": float(row_to_weight_ratio),
        "empirical_slow_transition_rate": float(emp_slow_acc),
        "reported_slow_acceptance_rate": reported_slow_acc,
        "acceptance_rate": float(true_slow_acc),
        "burn_in_frac": burn_in_frac,
        "cobaya_Rminus1_reported": cobaya_rminus1_reported,
        "computed_Rminus1_sampled": float(rminus1_sampled),
        "max_rank_split_rhat_sampled": float(max_rhat_sampled),
        "min_bulk_ess_sampled": float(min_bulk_ess_sampled) if min_bulk_ess_sampled < float("inf") else 0.0,
        "min_tail_ess_sampled": float(min_tail_ess_sampled) if min_tail_ess_sampled < float("inf") else 0.0,
        "max_rank_split_rhat_all": float(max_rhat_all),
        "min_bulk_ess_all": float(min_bulk_ess_all) if min_bulk_ess_all < float("inf") else 0.0,
        "min_tail_ess_all": float(min_tail_ess_all) if min_tail_ess_all < float("inf") else 0.0,
        "best_chain_chi2_data": float(best_chi2_data),
        "best_chain_minuslogpost": float(best_minuslogpost),
        "best_chain_sample": best_row_dict,
        "converged_strict": bool(converged),
        "parameters": param_diag,
    }


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 3:
        print("Usage: convergence_diagnostics.py <chain_prefix> <param1,param2,...>")
        sys.exit(1)
    prefix = Path(sys.argv[1])
    params = sys.argv[2].split(",")
    res = analyze_chain_set(prefix, params)
    print(json.dumps(res, indent=2))
