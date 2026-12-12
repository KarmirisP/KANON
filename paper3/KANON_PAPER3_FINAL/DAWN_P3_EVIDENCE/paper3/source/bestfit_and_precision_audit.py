#!/usr/bin/env python3
"""
Gate MCMC-08: Independent Best-Fit Optimization & High-Precision CLASS Audit.

For each converged model in RUN_MANIFEST.json:
  1. Reads the converged 4-chain samples and selects top 3 dispersed high-likelihood peaks.
  2. Performs independent local optimization (Powell + Nelder-Mead polish) for:
       (a) Pure data likelihood (-2 ln L = chi2_data_total), keeping priors only as domain bounds
       (b) Full log-posterior (-2 ln pi = chi2_data_total - 2 ln prior)
  3. Re-evaluates the global best-fit at higher CLASS precision:
       - Standard production setting (`hmcode`, `nonlinear_min_k_max=5.0`, `l_max_scalars=2508`)
       - Historical reference setting (`hmcode`, `nonlinear_min_k_max=25.0`, `l_max_scalars=2600`)
       - High-precision setting (`hmcode`, `nonlinear_min_k_max=25.0`, `l_max_scalars=2600`,
         `tol_perturbations_integration=1e-6`)
  4. Writes:
       - bestfits/BEST_FIT_PARAMETERS.json
       - likelihood_breakdown/DATASET_CHI2_BREAKDOWN.csv
       - diagnostics/NUMERICAL_PRECISION_AUDIT.json
"""

from __future__ import annotations

import argparse
import copy
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy.optimize import minimize

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
sys.path.insert(0, str(BASE / "source/class_v3_2_3_patched/python"))
sys.path.insert(0, str(BASE / "source"))

from cobaya.model import get_model
from convergence_diagnostics import load_cobaya_chain_files


def optimize_model(run_id: str, cfg_path: Path, max_slow_fev: int = 80) -> dict:
    cfg = yaml.safe_load(cfg_path.read_text())
    prefix = Path(cfg["output_prefix"])
    mcmc_opts = cfg["mcmc_options"]
    cosmo_names = list(mcmc_opts["cosmo_params"])
    nuis_names = list(mcmc_opts["nuis_params"])
    all_names = cosmo_names + nuis_names

    loaded = load_cobaya_chain_files(prefix)
    if not loaded:
        raise RuntimeError(f"No chain files found for {run_id}")

    cols = loaded[0][0]
    cidx = {c: i for i, c in enumerate(cols)}
    pooled = np.vstack([d for _, d in loaded])

    # Identify best sample by pure chi2_data and by minuslogpost
    idx_chi2 = int(np.argmin(pooled[:, cidx["chi2"]]))
    idx_mlp = int(np.argmin(pooled[:, cidx["minuslogpost"]]))

    # Also find a third dispersed candidate (top 1% by chi2, furthest from idx_chi2 in cosmo space)
    top_k = np.argsort(pooled[:, cidx["chi2"]])[: max(20, len(pooled) // 50)]
    X_top = np.column_stack([pooled[top_k, cidx[p]] for p in cosmo_names])
    sd_c = np.maximum(np.std(X_top, axis=0), 1e-8)
    dist_top = np.linalg.norm((X_top - X_top[0]) / sd_c, axis=1)
    idx_disp = int(top_k[int(np.argmax(dist_top))])

    starts = [
        ("chain_best_chi2", {p: float(pooled[idx_chi2, cidx[p]]) for p in all_names}),
        ("chain_best_post", {p: float(pooled[idx_mlp, cidx[p]]) for p in all_names}),
        ("chain_dispersed_peak", {p: float(pooled[idx_disp, cidx[p]]) for p in all_names}),
    ]

    model = get_model(cfg["cobaya_model"])
    lik_names = list(model.likelihood.keys())
    der_names = list(model.parameterization.derived_params().keys())
    bounds_arr = model.prior.bounds(confidence_for_unbounded=0.9999995)
    sampled_order = list(model.parameterization.sampled_params().keys())
    bounds = {name: (float(bounds_arr[i, 0]), float(bounds_arr[i, 1])) for i, name in enumerate(sampled_order)}

    lo_c = np.array([bounds[k][0] for k in cosmo_names], dtype=np.float64)
    hi_c = np.array([bounds[k][1] for k in cosmo_names], dtype=np.float64)
    lo_n = np.array([bounds[k][0] for k in nuis_names], dtype=np.float64)
    hi_n = np.array([bounds[k][1] for k in nuis_names], dtype=np.float64)
    sc_c = np.array([mcmc_opts["hessian_steps_cosmo"][k] for k in cosmo_names], dtype=np.float64) * 0.5
    sc_n = np.array([mcmc_opts["hessian_steps_nuis"][k] for k in nuis_names], dtype=np.float64) * 0.5

    def eval_pt(cd: dict[str, float], nd: dict[str, float]):
        lp = model.logposterior({**cd, **nd}, cached=True)
        if not np.isfinite(lp.logpost):
            return None
        comp = {lk: float(-2.0 * v) for lk, v in zip(lik_names, lp.loglikes)}
        der = {dk: float(v) for dk, v in zip(der_names, lp.derived)}
        return {
            "chi2_data_total": float(sum(comp.values())),
            "minusloglike_total": float(-np.sum(lp.loglikes)),
            "minuslogprior_total": float(-lp.logprior),
            "minuslogpost_total": float(-lp.logpost),
            "chi2_by_dataset": comp,
            "derived": der,
            "params": {**cd, **nd},
        }

    def opt_nuis(cd: dict[str, float], nd0: dict[str, float], mode: str) -> dict[str, float]:
        # Prime theory cache once
        _ = eval_pt(cd, nd0)
        x0 = np.array([nd0[k] for k in nuis_names], dtype=np.float64)

        def obj(u):
            xv = x0 + u * sc_n
            if np.any(xv <= lo_n) or np.any(xv >= hi_n):
                return 1e12
            nd = {k: float(v) for k, v in zip(nuis_names, xv)}
            r = eval_pt(cd, nd)
            if r is None:
                return 1e12
            return r["chi2_data_total"] if mode == "like" else (2.0 * r["minuslogpost_total"])

        res = minimize(obj, np.zeros_like(x0), method="Powell", options={"xtol": 1e-4, "ftol": 1e-5, "maxiter": 80})
        xb = np.clip(x0 + res.x * sc_n, lo_n + 1e-8, hi_n - 1e-8)
        return {k: float(v) for k, v in zip(nuis_names, xb)}

    def run_mode(mode: str) -> dict:
        best_res = None
        peak_records = []
        # Optimize from the two strongest distinct starting peaks
        use_starts = [starts[0], starts[2]] if mode == "like" else [starts[1], starts[2]]
        for s_label, s_pt in use_starts:
            cd0 = {k: s_pt[k] for k in cosmo_names}
            nd0 = opt_nuis(cd0, {k: s_pt[k] for k in nuis_names}, mode)
            xc0 = np.array([cd0[k] for k in cosmo_names], dtype=np.float64)
            cur_nd = [nd0]

            def obj_c(u):
                xv = xc0 + u * sc_c
                if np.any(xv <= lo_c) or np.any(xv >= hi_c):
                    return 1e12
                cd = {k: float(v) for k, v in zip(cosmo_names, xv)}
                r = eval_pt(cd, cur_nd[0])
                if r is None:
                    return 1e12
                # Quick A_planck/BK18 update at improved cosmology
                return r["chi2_data_total"] if mode == "like" else (2.0 * r["minuslogpost_total"])

            res_c = minimize(
                obj_c,
                np.zeros_like(xc0),
                method="Nelder-Mead",
                options={"xatol": 0.02, "fatol": 0.005, "maxfev": max_slow_fev},
            )
            xc_b = np.clip(xc0 + res_c.x * sc_c, lo_c + 1e-8, hi_c - 1e-8)
            cd_b = {k: float(v) for k, v in zip(cosmo_names, xc_b)}
            nd_b = opt_nuis(cd_b, cur_nd[0], mode)
            ev = eval_pt(cd_b, nd_b)
            peak_records.append({"start": s_label, "chi2_data": ev["chi2_data_total"], "minuslogpost": ev["minuslogpost_total"]})
            key = "chi2_data_total" if mode == "like" else "minuslogpost_total"
            if best_res is None or ev[key] < best_res[key]:
                best_res = ev
        best_res["multistart_peaks"] = peak_records
        return best_res

    print(f"[BESTFIT] Optimizing {run_id} (pure likelihood & full posterior)...", flush=True)
    t0 = time.perf_counter()
    bf_like = run_mode("like")
    bf_post = run_mode("post")

    # High-precision CLASS re-evaluation at bf_post (and bf_like)
    prec_checks = {}
    for plabel, mod_opts in [
        ("prod_hmcode_k5_l2508", {"nonlinear_min_k_max": 5.0, "l_max_scalars": 2508, "extra_precision": {}}),
        ("ref_hmcode_k25_l2600", {"nonlinear_min_k_max": 25.0, "l_max_scalars": 2600, "extra_precision": {}}),
        ("highprec_k25_l2600_tol1e-6", {"nonlinear_min_k_max": 25.0, "l_max_scalars": 2600, "extra_precision": {"tol_perturbations_integration": 1e-6}}),
    ]:
        info_p = copy.deepcopy(cfg["cobaya_model"])
        tkey = list(info_p["theory"].keys())[0]
        info_p["theory"][tkey].update(mod_opts)
        mp = get_model(info_p)
        lp = mp.logposterior(bf_post["params"], cached=False)
        comp = {lk: float(-2.0 * v) for lk, v in zip(mp.likelihood.keys(), lp.loglikes)}
        der = {dk: float(v) for dk, v in zip(mp.parameterization.derived_params().keys(), lp.derived)}
        prec_checks[plabel] = {
            "chi2_data_total": float(sum(comp.values())),
            "minuslogpost_total": float(-lp.logpost),
            "chi2_by_dataset": comp,
            "derived": der,
        }

    diff_ref = prec_checks["ref_hmcode_k25_l2600"]["chi2_data_total"] - prec_checks["prod_hmcode_k5_l2508"]["chi2_data_total"]
    diff_hi = prec_checks["highprec_k25_l2600_tol1e-6"]["chi2_data_total"] - prec_checks["prod_hmcode_k5_l2508"]["chi2_data_total"]
    print(
        f"  [DONE {run_id}] chi2_like={bf_like['chi2_data_total']:.4f}, chi2_post={bf_post['chi2_data_total']:.4f}, "
        f"Delta_k25={diff_ref:+.4f}, Delta_hi={diff_hi:+.4f} ({time.perf_counter()-t0:.1f}s)",
        flush=True,
    )

    return {
        "run_id": run_id,
        "best_fit_likelihood": bf_like,
        "best_fit_posterior": bf_post,
        "precision_audit": {
            "evaluations": prec_checks,
            "delta_chi2_ref_k25_vs_prod": diff_ref,
            "delta_chi2_highprec_vs_prod": diff_hi,
            "pass_under_0p05": abs(diff_ref) < 0.05 and abs(diff_hi) < 0.05,
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="*", help="Specific run_ids (default: all converged runs in RUN_MANIFEST.json)")
    args = ap.parse_args()

    manifest = json.loads((BASE / "RUN_MANIFEST.json").read_text())
    target_runs = args.runs or list(manifest["runs"].keys())

    bf_out = {}
    prec_out = {}
    csv_rows = []

    for rid in target_runs:
        meta = manifest["runs"][rid]
        prefix = Path(meta["chain_prefix"])
        if not list(prefix.parent.glob(f"{prefix.name}.*.txt")):
            continue
        res = optimize_model(rid, Path(meta["config_path"]))
        bf_out[rid] = {
            "best_fit_likelihood": res["best_fit_likelihood"],
            "best_fit_posterior": res["best_fit_posterior"],
        }
        prec_out[rid] = res["precision_audit"]
        for mode_label, bf in [("ML_data", res["best_fit_likelihood"]), ("MAP_post", res["best_fit_posterior"])]:
            row = {
                "run_id": rid,
                "opt_mode": mode_label,
                "chi2_data_total": round(bf["chi2_data_total"], 5),
                "minusloglike_total": round(bf["minusloglike_total"], 5),
                "minuslogprior_total": round(bf["minuslogprior_total"], 5),
                "minuslogpost_total": round(bf["minuslogpost_total"], 5),
            }
            for lk, v in bf["chi2_by_dataset"].items():
                row[lk] = round(v, 5)
            csv_rows.append(row)

    (BASE / "bestfits/BEST_FIT_PARAMETERS.json").write_text(json.dumps(bf_out, indent=2) + "\n")
    (BASE / "diagnostics/NUMERICAL_PRECISION_AUDIT.json").write_text(json.dumps(prec_out, indent=2) + "\n")

    if csv_rows:
        all_cols = list(csv_rows[0].keys())
        for r in csv_rows[1:]:
            for k in r.keys():
                if k not in all_cols:
                    all_cols.append(k)
        with open(BASE / "likelihood_breakdown/DATASET_CHI2_BREAKDOWN.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_cols)
            w.writeheader()
            for r in csv_rows:
                w.writerow(r)
    print("Saved BEST_FIT_PARAMETERS.json, DATASET_CHI2_BREAKDOWN.csv, NUMERICAL_PRECISION_AUDIT.json")


if __name__ == "__main__":
    main()
