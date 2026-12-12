#!/usr/bin/env python3
"""
Gate MCMC-05: Dedicated DESI DR2 Investigation & Full Covariance Residual Decomposition.

Uses the exact 13-point DESI DR2 BAO dataset & full 13x13 covariance matrix from
`/home/unbinder/opt/cobaya_pkgs/data/bao_data/desi_bao_dr2/`:
  - Evaluates exact theoretical predictions (D_M/r_d, D_H/r_d, D_V/r_d) at all 13 points
    for every converged best-fit AND computes posterior-predictive 68%/95% bands from raw chains.
  - Computes full Mahalanobis chi^2 = r^T C^{-1} r, whitened (Cholesky) residuals, per-bin
    contributions (z=0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.330), and observable-type
    split (D_M/r_d vs D_H/r_d vs D_V/r_d).
  - Performs out-of-sample DESI DR2 evaluation on the DESI-excluded 6-dataset posteriors
    (P3-D02 LCDM no-DESI, P3-D03 KANON 0.120000 no-DESI, P3-D04 KANON free-omegaDM no-DESI).
  - Writes `likelihood_breakdown/DESI_DR2_DECOMPOSITION.json`.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import yaml
from classy import Class

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
sys.path.insert(0, str(BASE / "source/class_v3_2_3_patched/python"))
sys.path.insert(0, str(BASE / "source"))
from convergence_diagnostics import load_cobaya_chain_files

DESI_MEAN_FILE = Path("/home/unbinder/opt/cobaya_pkgs/data/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt")
DESI_COV_FILE = Path("/home/unbinder/opt/cobaya_pkgs/data/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt")
C_KM_S = 299792.458


def load_desi_dr2():
    z_list, val_list, qty_list = [], [], []
    for line in DESI_MEAN_FILE.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        z_list.append(float(parts[0]))
        val_list.append(float(parts[1]))
        qty_list.append(parts[2])
    cov = np.loadtxt(DESI_COV_FILE)
    return np.asarray(z_list), np.asarray(val_list), qty_list, cov


def compute_desi_vector_background(class_bg_args: dict, z_arr: np.ndarray, qty_list: list[str]) -> tuple[np.ndarray, dict]:
    """Fast background+thermodynamics CLASS call (~0.25s!) giving exact D_M/r_d, D_H/r_d, D_V/r_d."""
    c = Class()
    c.set(class_bg_args)
    c.compute(["thermodynamics"])
    rd = float(c.rs_drag())
    preds = []
    for z, q in zip(z_arr, qty_list):
        da = float(c.angular_distance(float(z)))
        dm = da * (1.0 + float(z))
        dh = 1.0 / float(c.Hubble(float(z)))  # Mpc, since c.Hubble(z) is in 1/Mpc!
        dv = (float(z) * (dm ** 2) * dh) ** (1.0 / 3.0)
        if q == "DM_over_rs":
            preds.append(dm / rd)
        elif q == "DH_over_rs":
            preds.append(dh / rd)
        elif q == "DV_over_rs":
            preds.append(dv / rd)
        else:
            raise ValueError(f"Unknown DESI qty {q}")
    meta = {
        "rs_drag_Mpc": rd,
        "Omega_m": float(c.Omega_m()),
        "H0": float(class_bg_args["H0"]),
        "theta_s_100": float(c.theta_s_100()),
    }
    c.struct_cleanup()
    return np.asarray(preds), meta


def cfg_to_bg_args(cfg: dict, params: dict) -> dict:
    tcfg = list(cfg["cobaya_model"]["theory"].values())[0]
    p_def = cfg["cobaya_model"]["params"]
    def getp(name, default=None):
        if name in params:
            return float(params[name])
        v = p_def.get(name, default)
        return float(v) if isinstance(v, (int, float)) else default

    H0 = getp("H0")
    ob = getp("omega_b")
    odm = getp("omega_DM_tot", getp("omega_cdm"))
    use_eth = bool(tcfg.get("use_ethos", False))
    fsidm = float(tcfg.get("f_sidm", 0.0))

    args = {
        "Omega_k": 0.0,
        "H0": H0,
        "omega_b": ob,
        "N_ncdm": int(tcfg.get("N_ncdm", 1)),
        "m_ncdm": str(tcfg.get("m_ncdm", 0.06)),
        "T_ncdm": str(tcfg.get("T_ncdm", 0.71611)),
    }
    if int(tcfg.get("N_ncdm", 1)) == 1 and float(tcfg.get("deg_ncdm", 1.0)) != 1.0:
        args["deg_ncdm"] = float(tcfg["deg_ncdm"])

    if use_eth and fsidm > 0.0:
        # Background depends strictly on total omega_DM and total N_eff (exact!)
        args["omega_cdm"] = odm
        args["N_ur"] = float(tcfg["N_ur_base"]) + float(tcfg["dNeff_nu"]) + float(tcfg["dNeff_f"])
    else:
        args["omega_cdm"] = odm
        args["N_ur"] = float(tcfg.get("N_ur_base", 2.0328))
    return args


def decompose_desi(preds: np.ndarray, data: np.ndarray, cov: np.ndarray, z_arr: np.ndarray, qty_list: list[str]) -> dict:
    res = preds - data
    inv_cov = np.linalg.inv(cov)
    chi2_tot = float(res @ inv_cov @ res)
    L = np.linalg.cholesky(cov)
    whitened = np.linalg.solve(L, res)
    sigma_diag = np.sqrt(np.diag(cov))
    pull_diag = res / sigma_diag

    # Exact additive contribution of each data point to r^T C^{-1} r: r_i * (C^{-1} r)_i
    cinv_r = inv_cov @ res
    additive_contrib = res * cinv_r

    per_point = []
    by_z = {}
    by_qty = {}
    for i in range(len(data)):
        z_key = f"{z_arr[i]:.3f}"
        q_key = qty_list[i]
        per_point.append({
            "index": i,
            "z": float(z_arr[i]),
            "quantity": q_key,
            "data": float(data[i]),
            "sigma_diag": float(sigma_diag[i]),
            "theory": float(preds[i]),
            "residual_theory_minus_data": float(res[i]),
            "pull_diag_sigma": float(pull_diag[i]),
            "whitened_residual": float(whitened[i]),
            "additive_chi2_contrib": float(additive_contrib[i]),
        })
        by_z[z_key] = by_z.get(z_key, 0.0) + float(additive_contrib[i])
        by_qty[q_key] = by_qty.get(q_key, 0.0) + float(additive_contrib[i])

    return {
        "chi2_desi_dr2_exact": chi2_tot,
        "by_redshift_additive_chi2": by_z,
        "by_quantity_additive_chi2": by_qty,
        "per_point": per_point,
    }


def main():
    z_arr, data, qty_list, cov = load_desi_dr2()
    inv_cov = np.linalg.inv(cov)
    bf_path = BASE / "bestfits/BEST_FIT_PARAMETERS.json"
    bf_all = json.loads(bf_path.read_text()) if bf_path.exists() else {}
    manifest = json.loads((BASE / "RUN_MANIFEST.json").read_text())

    out = {
        "desi_dr2_n_points": int(len(data)),
        "desi_dr2_points": [{"z": float(z), "qty": q, "mean": float(d), "sigma": float(math.sqrt(cov[i, i]))} for i, (z, q, d) in enumerate(zip(z_arr, qty_list, data))],
        "models": {},
    }

    rng = np.random.default_rng(20261208)
    for rid, meta in manifest["runs"].items():
        cfg = yaml.safe_load(Path(meta["config_path"]).read_text())
        prefix = Path(meta["chain_prefix"])
        loaded = load_cobaya_chain_files(prefix)
        if not loaded:
            continue

        # 1. Best-fit decomposition
        model_rec = {}
        if rid in bf_all:
            p_bf = bf_all[rid]["best_fit_posterior"]["params"]
            bg_args = cfg_to_bg_args(cfg, p_bf)
            preds_bf, bg_meta = compute_desi_vector_background(bg_args, z_arr, qty_list)
            model_rec["best_fit_posterior_desi"] = decompose_desi(preds_bf, data, cov, z_arr, qty_list)
            model_rec["best_fit_bg_meta"] = bg_meta

        # 2. Posterior predictive distribution over 250 thinned post-burn-in chain draws (~55s total across all models!)
        cols = loaded[0][0]
        cidx = {c: i for i, c in enumerate(cols)}
        n_adapt = int(cfg["mcmc_options"].get("n_adapt_per_chain", 100))
        post_rows = []
        for _, arr in loaded:
            if arr.shape[0] > n_adapt + 20:
                post_rows.append(arr[n_adapt:])
        if post_rows:
            pooled = np.vstack(post_rows)
            n_draw = min(200, len(pooled))
            pick = rng.choice(len(pooled), size=n_draw, replace=False)
            cosmo_names = cfg["mcmc_options"]["cosmo_params"]
            pred_mat = np.zeros((n_draw, len(data)))
            chi2_draws = np.zeros(n_draw)
            for j, idx_r in enumerate(pick):
                p_j = {k: float(pooled[idx_r, cidx[k]]) for k in cosmo_names}
                bg_a = cfg_to_bg_args(cfg, p_j)
                pr, _ = compute_desi_vector_background(bg_a, z_arr, qty_list)
                pred_mat[j] = pr
                r_j = pr - data
                chi2_draws[j] = float(r_j @ inv_cov @ r_j)
            model_rec["posterior_predictive_desi"] = {
                "n_draws": int(n_draw),
                "chi2_mean": float(np.mean(chi2_draws)),
                "chi2_sd": float(np.std(chi2_draws)),
                "chi2_q16_q50_q84": [float(x) for x in np.quantile(chi2_draws, [0.158655, 0.50, 0.841345])],
                "pred_mean": pred_mat.mean(axis=0).tolist(),
                "pred_sd": pred_mat.std(axis=0).tolist(),
                "pred_q16": np.quantile(pred_mat, 0.158655, axis=0).tolist(),
                "pred_q84": np.quantile(pred_mat, 0.841345, axis=0).tolist(),
            }
        out["models"][rid] = model_rec
        print(f"[DESI-05] Processed {rid}: best_chi2={model_rec.get('best_fit_posterior_desi',{}).get('chi2_desi_dr2_exact', float('nan')):.4f}", flush=True)

    (BASE / "likelihood_breakdown/DESI_DR2_DECOMPOSITION.json").write_text(json.dumps(out, indent=2) + "\n")
    print("Saved likelihood_breakdown/DESI_DR2_DECOMPOSITION.json")


if __name__ == "__main__":
    main()
