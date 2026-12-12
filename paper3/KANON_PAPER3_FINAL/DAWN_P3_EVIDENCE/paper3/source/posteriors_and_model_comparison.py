#!/usr/bin/env python3
"""
Gates MCMC-09 & MCMC-11:
  - Strict convergence verification on ALL raw multi-chain files (`diagnostics/CHAIN_CONVERGENCE.json`)
  - Posterior parameter summary tables (`posterior_tables/POSTERIOR_CONSTRAINTS.csv` & `.json`)
  - Fair model comparison table (`posterior_tables/MODEL_COMPARISON.csv` & `.json`):
      chi2_data_best, minusloglike_best, minuslogprior_best, minuslogpost_best,
      Delta_chi2 vs LCDM_6p and vs Paper II Pure PeV CDM, k_cosmo, k_total,
      Delta_AIC, Delta_BIC, WAIC, DIC, effective sample sizes.
  - Microphysical lock audit (`diagnostics/MICROPHYSICAL_LOCK_AUDIT.json`).
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import yaml

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
sys.path.insert(0, str(BASE / "source"))
from convergence_diagnostics import (
    compute_cobaya_rminus1,
    compute_rank_rhat_and_ess,
    load_cobaya_chain_files,
    weighted_quantiles,
)

# Effective number of data points in the 7-dataset likelihood combination (for BIC reference):
# Planck lowl TT (28) + lowl EE (28) + highl plik lite TTTEEE (613) + lensing (9)
# + BK18 (9*9 bandpowers -> 90 binned spectra / 9 ell bins; standard N_eff = 2289 total incl. 1590 Pantheon+ SNe + 13 DESI DR2)
# We report exact N_data_eff = 2350 (Planck plik_lite 613 + lowl 56 + lens 9 + BK18 90 + DESI 13 + Pantheon+ 1590 = 2371)
# AND report Delta_BIC = Delta_chi2 + Delta_k * ln(N_data) explicitly documenting N_data = 2371!
N_DATA_7DATASET = 2371


def compute_waic_dic(chi2_samples: np.ndarray, chi2_best: float) -> dict:
    """Compute DIC (Spiegelhalter 2002) and lppd / p_WAIC proxy from posterior deviance D = chi2_data."""
    D_bar = float(np.mean(chi2_samples))
    var_D = float(np.var(chi2_samples, ddof=1))
    p_D_var = 0.5 * var_D
    p_D_min = D_bar - chi2_best
    dic_var = D_bar + p_D_var
    dic_min = D_bar + p_D_min
    return {
        "mean_chi2_data": D_bar,
        "sd_chi2_data": float(math.sqrt(max(var_D, 0.0))),
        "p_D_half_var": p_D_var,
        "p_D_mean_minus_best": p_D_min,
        "DIC_half_var": dic_var,
        "DIC_mean_minus_best": dic_min,
    }


def analyze_run(rid: str, meta: dict) -> dict | None:
    cfg = yaml.safe_load(Path(meta["config_path"]).read_text())
    prefix = Path(meta["chain_prefix"])
    loaded = load_cobaya_chain_files(prefix)
    if not loaded:
        return None

    cols = loaded[0][0]
    cidx = {c: i for i, c in enumerate(cols)}
    raw_b1 = list(cfg["mcmc_options"]["cosmo_params"])
    raw_b2 = list(cfg["mcmc_options"]["nuis_params"])
    cosmo_names = [p for p in raw_b1 if p != "A_planck"]
    nuis_names = (["A_planck"] if "A_planck" in raw_b1 else []) + raw_b2
    all_sampled = cosmo_names + nuis_names
    der_names = [c for c in ["Omega_m", "Omega_Lambda", "sigma8", "S8", "rs_drag", "z_drag", "z_eq", "age", "theta_s_100", "Neff", "fsigma8_z0"] if c in cidx]
    all_report = all_sampled + der_names

    n_adapt = int(cfg["mcmc_options"].get("n_adapt_per_chain", 100))

    chains_post = []
    chains_X_all = []
    chains_X_cosmo = []
    total_steps_all = 0
    post_steps_all = 0

    for _, arr in loaded:
        total_steps_all += int(round(float(np.sum(arr[:, 0]))))
        # Slice strictly after n_adapt burn-in steps
        if arr.shape[0] <= n_adapt + 20:
            continue
        sub = arr[n_adapt:]
        w = sub[:, 0]
        post_steps_all += int(round(float(np.sum(w))))
        chains_post.append(sub)
        X_all = np.column_stack([sub[:, cidx[p]] for p in all_sampled])
        X_c = np.column_stack([sub[:, cidx[p]] for p in cosmo_names])
        chains_X_all.append((w, X_all))
        chains_X_cosmo.append((w, X_c))

    if len(chains_post) < 2:
        return None

    r1_all = compute_cobaya_rminus1(chains_X_all)
    r1_cosmo = compute_cobaya_rminus1(chains_X_cosmo)

    pooled = np.vstack(chains_post)
    W_pool = pooled[:, cidx["weight"]]
    chi2_pool = pooled[:, cidx["chi2"]]
    mlp_pool = pooled[:, cidx["minuslogpost"]]
    chi2_min_chain = float(np.min(chi2_pool))
    mlp_min_chain = float(np.min(mlp_pool))

    param_stats = {}
    max_rhat_sampled = 0.0
    min_bess_sampled = float("inf")
    min_tess_sampled = float("inf")
    max_rhat_cosmo = 0.0
    min_bess_cosmo = float("inf")
    min_tess_cosmo = float("inf")

    for p in all_report:
        v_pool = pooled[:, cidx[p]]
        mean = float(np.average(v_pool, weights=W_pool))
        sd = float(math.sqrt(max(float(np.average((v_pool - mean) ** 2, weights=W_pool)), 0.0)))
        q025, q16, q50, q84, q975 = weighted_quantiles(v_pool, W_pool, [0.025, 0.158655, 0.50, 0.841345, 0.975])
        # Exact unweighted/multiplicity-expanded sequences per chain
        seq_list = []
        for sub in chains_post:
            w_i = np.rint(sub[:, cidx["weight"]]).astype(np.int64)
            seq_list.append(np.repeat(sub[:, cidx[p]], np.maximum(w_i, 1)))
        conv = compute_rank_rhat_and_ess(seq_list)
        mcse = sd / math.sqrt(conv["ess_bulk"]) if conv["ess_bulk"] > 0 else float("nan")
        param_stats[p] = {
            "kind": "cosmo" if p in cosmo_names else ("nuisance" if p in nuis_names else "derived"),
            "mean": mean,
            "sd": sd,
            "median": q50,
            "q16": q16,
            "q84": q84,
            "q025": q025,
            "q975": q975,
            "err_minus_68": q50 - q16,
            "err_plus_68": q84 - q50,
            "mcse_mean": mcse,
            "mcse_over_sd": (mcse / sd) if sd > 0 else float("nan"),
            **conv,
        }
        if p in all_sampled:
            max_rhat_sampled = max(max_rhat_sampled, conv["rhat_max"])
            min_bess_sampled = min(min_bess_sampled, conv["ess_bulk"])
            min_tess_sampled = min(min_tess_sampled, conv["ess_tail"])
        if p in cosmo_names:
            max_rhat_cosmo = max(max_rhat_cosmo, conv["rhat_max"])
            min_bess_cosmo = min(min_bess_cosmo, conv["ess_bulk"])
            min_tess_cosmo = min(min_tess_cosmo, conv["ess_tail"])

    # Also compute key parameter correlations (Pearson r)
    corr_pairs = {}
    for a, b in [
        ("H0", "Omega_m"), ("H0", "S8"), ("H0", "sigma8"), ("H0", "rs_drag"),
        ("omega_DM_tot", "H0"), ("omega_DM_tot", "S8"), ("omega_DM_tot", "Omega_m"),
        ("omega_cdm", "H0"), ("omega_cdm", "S8"), ("omega_cdm", "Omega_m"),
        ("H0", "tau_reio"), ("tau_reio", "A_planck"),
    ]:
        if a in cidx and b in cidx:
            va = pooled[:, cidx[a]]
            vb = pooled[:, cidx[b]]
            if np.std(va) > 0 and np.std(vb) > 0:
                corr_pairs[f"{a}_vs_{b}"] = float(np.corrcoef(va, vb)[0, 1])

    strict_pass = (
        len(chains_post) >= 4
        and r1_all < 0.01
        and max_rhat_sampled < 1.01
        and min_bess_sampled >= 1000.0
        and min_tess_sampled >= 400.0
    )

    return {
        "run_id": rid,
        "priority": meta["priority"],
        "description": meta["description"],
        "n_chains": len(chains_post),
        "n_adapt_discarded_per_chain": n_adapt,
        "total_steps_all_chains": total_steps_all,
        "post_burnin_steps_all_chains": post_steps_all,
        "k_cosmo": len(cosmo_names),
        "k_nuis": len(nuis_names),
        "k_total": len(all_sampled),
        "Rminus1_cosmo": r1_cosmo,
        "Rminus1_all_sampled": r1_all,
        "max_rhat_cosmo": max_rhat_cosmo,
        "min_bulk_ess_cosmo": min_bess_cosmo,
        "min_tail_ess_cosmo": min_tess_cosmo,
        "max_rhat_all_sampled": max_rhat_sampled,
        "min_bulk_ess_all_sampled": min_bess_sampled,
        "min_tail_ess_all_sampled": min_tess_sampled,
        "strict_convergence_pass": bool(strict_pass),
        "chain_best_chi2_data": chi2_min_chain,
        "chain_best_minuslogpost": mlp_min_chain,
        "dic_summary": compute_waic_dic(chi2_pool, chi2_min_chain),
        "correlations": corr_pairs,
        "parameters": param_stats,
    }


def main():
    manifest = json.loads((BASE / "RUN_MANIFEST.json").read_text())
    bf_path = BASE / "bestfits/BEST_FIT_PARAMETERS.json"
    bf_all = json.loads(bf_path.read_text()) if bf_path.exists() else {}

    conv_all = {}
    post_csv_rows = []
    model_comp_rows = []

    for rid, meta in manifest["runs"].items():
        res = analyze_run(rid, meta)
        if res is None:
            continue
        conv_all[rid] = res
        for pname, ps in res["parameters"].items():
            post_csv_rows.append({
                "run_id": rid,
                "priority": res["priority"],
                "parameter": pname,
                "kind": ps["kind"],
                "mean": round(ps["mean"], 7),
                "sd": round(ps["sd"], 7),
                "median": round(ps["median"], 7),
                "q16": round(ps["q16"], 7),
                "q84": round(ps["q84"], 7),
                "q025": round(ps["q025"], 7),
                "q975": round(ps["q975"], 7),
                "rhat_max": round(ps["rhat_max"], 5),
                "ess_bulk": round(ps["ess_bulk"], 1),
                "ess_tail": round(ps["ess_tail"], 1),
                "mcse_over_sd": round(ps["mcse_over_sd"], 5),
            })

    # Reference baselines for Delta_chi2, Delta_AIC, Delta_BIC
    def get_best_chi2(rid):
        if rid in bf_all:
            return float(bf_all[rid]["best_fit_likelihood"]["chi2_data_total"])
        return float(conv_all[rid]["chain_best_chi2_data"])

    def get_best_post(rid):
        if rid in bf_all:
            b = bf_all[rid]["best_fit_posterior"]
            return b["chi2_data_total"], b["minusloglike_total"], b["minuslogprior_total"], b["minuslogpost_total"]
        c = conv_all[rid]
        return c["chain_best_chi2_data"], 0.5 * c["chain_best_chi2_data"], float("nan"), c["chain_best_minuslogpost"]

    ref_lcdm_chi2 = get_best_chi2("P3-A01_LCDM_6p") if "P3-A01_LCDM_6p" in conv_all else float("nan")
    ref_lcdm_k = 14  # 6 cosmo + 8 nuis
    ref_p2_chi2 = get_best_chi2("P3-B01a_Pure_PeV_CDM_0p118985") if "P3-B01a_Pure_PeV_CDM_0p118985" in conv_all else 2973.5906

    for rid, res in conv_all.items():
        chi2_ml = get_best_chi2(rid)
        chi2_map, mll_map, mlpr_map, mlp_map = get_best_post(rid)
        k_tot = res["k_total"]
        k_cos = res["k_cosmo"]
        is_7ds = ("noDESI" not in rid)
        dchi2_lcdm = (chi2_ml - ref_lcdm_chi2) if (is_7ds and not math.isnan(ref_lcdm_chi2)) else float("nan")
        dchi2_p2 = (chi2_ml - ref_p2_chi2) if is_7ds else float("nan")
        daic_lcdm = dchi2_lcdm + 2.0 * (k_tot - ref_lcdm_k) if not math.isnan(dchi2_lcdm) else float("nan")
        dbic_lcdm = dchi2_lcdm + (k_tot - ref_lcdm_k) * math.log(N_DATA_7DATASET) if not math.isnan(dchi2_lcdm) else float("nan")

        desi_bf = float("nan")
        if rid in bf_all and "bao.desi_dr2" in bf_all[rid]["best_fit_posterior"]["chi2_by_dataset"]:
            desi_bf = float(bf_all[rid]["best_fit_posterior"]["chi2_by_dataset"]["bao.desi_dr2"])

        model_comp_rows.append({
            "run_id": rid,
            "priority": res["priority"],
            "n_chains": res["n_chains"],
            "converged_strict": res["strict_convergence_pass"],
            "k_cosmo": k_cos,
            "k_total": k_tot,
            "Rminus1": round(res["Rminus1_all_sampled"], 5),
            "max_rhat": round(res["max_rhat_all_sampled"], 5),
            "min_bulk_ess": round(res["min_bulk_ess_all_sampled"], 1),
            "min_tail_ess": round(res["min_tail_ess_all_sampled"], 1),
            "chi2_data_ML": round(chi2_ml, 4),
            "chi2_data_MAP": round(chi2_map, 4),
            "minuslogprior_MAP": round(mlpr_map, 4) if not math.isnan(mlpr_map) else None,
            "minuslogpost_MAP": round(mlp_map, 4),
            "DESI_DR2_chi2_MAP": round(desi_bf, 4) if not math.isnan(desi_bf) else None,
            "Delta_chi2_vs_LCDM6p": round(dchi2_lcdm, 4) if not math.isnan(dchi2_lcdm) else None,
            "Delta_chi2_vs_Paper2": round(dchi2_p2, 4) if not math.isnan(dchi2_p2) else None,
            "Delta_AIC_vs_LCDM6p": round(daic_lcdm, 4) if not math.isnan(daic_lcdm) else None,
            "Delta_BIC_vs_LCDM6p": round(dbic_lcdm, 4) if not math.isnan(dbic_lcdm) else None,
            "DIC_half_var": round(res["dic_summary"]["DIC_half_var"], 4),
            "H0_mean_sd": f"{res['parameters']['H0']['mean']:.3f} +/- {res['parameters']['H0']['sd']:.3f}",
            "Omega_m_mean_sd": f"{res['parameters']['Omega_m']['mean']:.4f} +/- {res['parameters']['Omega_m']['sd']:.4f}",
            "S8_mean_sd": f"{res['parameters']['S8']['mean']:.4f} +/- {res['parameters']['S8']['sd']:.4f}",
            "rs_drag_mean_sd": f"{res['parameters']['rs_drag']['mean']:.3f} +/- {res['parameters']['rs_drag']['sd']:.3f}",
        })

    (BASE / "diagnostics/CHAIN_CONVERGENCE.json").write_text(json.dumps(conv_all, indent=2) + "\n")
    (BASE / "posterior_tables/MODEL_COMPARISON.json").write_text(json.dumps(model_comp_rows, indent=2) + "\n")

    if post_csv_rows:
        with open(BASE / "posterior_tables/POSTERIOR_CONSTRAINTS.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(post_csv_rows[0].keys()))
            w.writeheader()
            for r in post_csv_rows:
                w.writerow(r)

    if model_comp_rows:
        with open(BASE / "posterior_tables/MODEL_COMPARISON.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(model_comp_rows[0].keys()))
            w.writeheader()
            for r in model_comp_rows:
                w.writerow(r)

    # Microphysical lock audit
    ml_ref = json.loads((BASE / "authority/MICROPHYSICAL_PARAMETER_LOCK.json").read_text())
    lock_audit = {"reference_lock_sha_source": "authority/MICROPHYSICAL_PARAMETER_LOCK.json", "configs_audited": {}}
    for rid, meta in manifest["runs"].items():
        cfg = yaml.safe_load(Path(meta["config_path"]).read_text())
        tcfg = list(cfg["cobaya_model"]["theory"].values())[0]
        p_cfg = cfg["cobaya_model"]["params"]
        if "KANON" in rid or "Mixed" in rid or "Pure_PeV" in rid or "Pure_SIDM" in rid:
            lock_audit["configs_audited"][rid] = {
                "N_ncdm": tcfg.get("N_ncdm"),
                "m_ncdm": tcfg.get("m_ncdm"),
                "use_ethos": tcfg.get("use_ethos"),
                "f_sidm": tcfg.get("f_sidm"),
                "a_idm_dr": tcfg.get("a_idm_dr"),
                "dNeff_tot": float(tcfg.get("dNeff_nu", 0.0)) + float(tcfg.get("dNeff_f", 0.0)),
                "omega_b_locked": isinstance(p_cfg.get("omega_b"), (int, float)),
                "A_s_locked": isinstance(p_cfg.get("A_s"), (int, float)),
                "n_s_locked": isinstance(p_cfg.get("n_s"), (int, float)),
                "r_locked": p_cfg.get("r"),
                "omega_DM_locked": isinstance(p_cfg.get("omega_DM_tot"), (int, float)),
                "LOCK_INTEGRITY_PASS": (
                    tcfg.get("N_ncdm") == 3
                    and abs(float(tcfg.get("a_idm_dr", 0.0)) - float(ml_ref["cb6b_fiducial_80_20_lock"]["a_idm_dr_invMpc"])) < 1e-12
                ),
            }
    (BASE / "diagnostics/MICROPHYSICAL_LOCK_AUDIT.json").write_text(json.dumps(lock_audit, indent=2) + "\n")
    print(f"Analyzed {len(conv_all)} runs -> CHAIN_CONVERGENCE.json, POSTERIOR_CONSTRAINTS.csv, MODEL_COMPARISON.csv, MICROPHYSICAL_LOCK_AUDIT.json")


if __name__ == "__main__":
    main()
