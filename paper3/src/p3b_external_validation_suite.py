#!/usr/bin/env python3
"""
KANON Paper III — Phases 3B-3E: Complete External Galactic, dSph, Group & Cluster Validation
============================================================================================
Evaluates ALL locked Class 2 external datasets (ZERO known prior fitting) + Class 1
historical diagnostics using the ACTUAL CB6D two-component gravothermal solver across
all 5 predefined branches (CDM, CB75, CB80, CB90, CB100) and BOTH circular-action and
Gnedin et al. (2004) adiabatic CDM responses:
  3B. LITTLE THINGS (17 Class 2 disjoint dwarf irregulars, Oh+2015 VizieR J/AJ/149/180)
  3C. GHASP (47 Class 2 disjoint massive spirals, Epinat+2008 & Korsaga+2019)
  3D. Milky Way dSphs (4 historical K17 + 8 Class 2 disjoint with Gaia eDR3 orbits)
  3E. Newman+2013 Relaxed Clusters (5 Class 2 disjoint + 2 Class 1 overlap) &
      Newman+2015 Galaxy-Group Strong Lenses (10 Class 2 disjoint) — strictly separate!
"""

from __future__ import annotations

import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import i0, i1, k0, k1

ROOT = Path(__file__).resolve().parent.parent
RESEARCH = ROOT.parent
CB6_SRC = RESEARCH / "KANON_PAPER3_CB6_CLOSURE/src"
PARSED = ROOT / "data/parsed"
TRANS_CACHE = ROOT / "data/cb6d_dense_transport_cache.npz"

sys.path.insert(0, str(CB6_SRC))
import cb6d_dense_transport_and_halo_validation as cb6d

G_ASTRO = cb6d.G_ASTRO
RHO_CRIT = cb6d.RHO_CRIT
CM2_G_TO_KPC2_MSUN = cb6d.CM2_G_TO_KPC2_MSUN

_TR = np.load(TRANS_CACHE)
LOG_V1D = np.log(_TR["v1d_grid"])
LOG_SMFP = np.log(_TR["smfp_grid"] * CM2_G_TO_KPC2_MSUN)
LOG_LMFP = np.log(_TR["lmfp_grid"] * CM2_G_TO_KPC2_MSUN)


def dm14_log10_c200(log10_M200: float, z: float = 0.0) -> float:
    # Dutton & Maccio (2014) Table 3 z-evolution: a(z) = 0.520 + (0.905 - 0.520) exp(-0.617 z^1.21), b(z) = -0.101 + 0.026 z
    a_z = 0.520 + (0.905 - 0.520) * math.exp(-0.617 * (z ** 1.21))
    b_z = -0.101 + 0.026 * z
    return a_z + b_z * (log10_M200 - 12.17134)


def nfw_m_enc(M200: float, c200: float, r: np.ndarray) -> np.ndarray:
    R200 = (3.0 * M200 / (800.0 * math.pi * RHO_CRIT)) ** (1.0 / 3.0)
    rs = R200 / c200
    gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
    y = r / rs
    return M200 * (np.log(1.0 + y) - y / (1.0 + y)) / gc


def freeman_disk_v2(r: np.ndarray, M_disk: float, h_kpc: float) -> np.ndarray:
    """Exact Freeman (1970) thin exponential disk rotation velocity squared: V^2(r) = 2 G M_d / h * y^2 [I0 K0 - I1 K1]."""
    y = np.clip(r / (2.0 * h_kpc), 1e-4, 25.0)
    bess = np.maximum(i0(y) * k0(y) - i1(y) * k1(y), 0.0)
    return 2.0 * G_ASTRO * M_disk / h_kpc * (y * y) * bess


def hernquist_v2(r: np.ndarray, M_star: float, Re_kpc: float) -> np.ndarray:
    """Hernquist (1990) spherical bulge/BCG model with a = Re / 1.8153: M(<r) = M_* r^2 / (r + a)^2."""
    if M_star <= 0.0 or Re_kpc <= 0.0:
        return np.zeros_like(r)
    a = Re_kpc / 1.8153
    m_enc = M_star * (r * r) / ((r + a) ** 2)
    return G_ASTRO * m_enc / r


def eval_halo_v(f_sidm: float, M200: float, c200: float, r: np.ndarray, v2_bar: np.ndarray, gnedin_cdm: bool = False, n_shells: int = 112, age_Gyr: float = 10.0):
    if f_sidm <= 0.0:
        m_enc = nfw_m_enc(M200, c200, r)
        v_tot = np.sqrt(np.maximum(v2_bar + G_ASTRO * m_enc / r, 0.0))
        return m_enc, v_tot, 0, age_Gyr, 0.0, 0.0, 0.0
    res = cb6d.evolve_cb6d_halo(
        M200, c200, f_sidm, r, np.maximum(v2_bar, 0.0), r,
        LOG_V1D, LOG_SMFP, LOG_LMFP, -1.0, 0.5, age_Gyr, n_shells, 0.5,
        adiabatic_cdm=True, gnedin_cdm=gnedin_cdm, zero_conduction=False, max_steps=6000,
    )
    m_enc, status, t_reach, hse, cdm_r, dM_err, dE_err, n_acc, n_rej = res
    v_tot = np.sqrt(np.maximum(v2_bar + G_ASTRO * m_enc / r, 0.0))
    return m_enc, v_tot, int(status), float(t_reach), float(hse), float(dM_err), float(dE_err)


# =============================================================================
# 3B. LITTLE THINGS (17 Class 2 Disjoint Dwarf Irregulars)
# =============================================================================
def fit_lt_galaxy(args):
    g, f_sidm, gnedin_cdm, n_shells = args
    r = np.asarray(g["r_kpc"], dtype=float)
    vobs = np.asarray(g["vobs_kms"], dtype=float)
    ev = np.asarray(g["ev_kms"], dtype=float)
    v2b = np.asarray(g["v2bar_kms2"], dtype=float)

    best_obj, best_x = 1e30, np.array([10.0, 1.1])
    for lM in [9.2, 9.8, 10.4, 11.0]:
        lc = dm14_log10_c200(lM)
        _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
        if st == 0 and abs(tr - 10.0) < 1e-4:
            cd = float(np.sum(((vt - vobs) / ev) ** 2))
            if cd < best_obj:
                best_obj, best_x = cd, np.array([lM, lc])

    def obj(x):
        lM, lc = float(x[0]), float(x[1])
        if not (8.0 <= lM <= 12.8 and 0.25 <= lc <= 1.80):
            return 1e12
        _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
        if st != 0 or abs(tr - 10.0) > 1e-4 or not np.all(np.isfinite(vt)):
            return 1e11
        return float(np.sum(((vt - vobs) / ev) ** 2)) + ((lc - dm14_log10_c200(lM)) / 0.11) ** 2

    opt = minimize(obj, best_x, method="Nelder-Mead", options={"xatol": 5e-3, "fatol": 5e-2, "maxiter": 70})
    lM, lc = float(opt.x[0]), float(opt.x[1])
    _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
    cd = float(np.sum(((vt - vobs) / ev) ** 2))
    cp = float(((lc - dm14_log10_c200(lM)) / 0.11) ** 2)
    ok_num = bool(st == 0 and abs(tr - 10.0) < 1e-4 and hse < 1e-4 and de < 1e-3 and np.all(np.isfinite(vt)))
    return {
        "galaxy": g["galaxy"], "n_pts": int(len(r)), "log10_M200": lM, "log10_c200": lc,
        "chi2_data": cd, "chi2_prior": cp, "chi2_total": cd + cp,
        "status": st, "t_reached_Gyr": tr, "hse_res": hse, "mass_err": dm, "energy_err": de, "num_certified": ok_num,
    }


# =============================================================================
# 3C. GHASP (47 Class 2 Disjoint Massive Spirals)
# =============================================================================
def fit_ghasp_galaxy(args):
    g, f_sidm, gnedin_cdm, n_shells = args
    r = np.asarray(g["r_kpc"], dtype=float)
    vobs = np.asarray(g["vobs_kms"], dtype=float)
    ev = np.asarray(g["ev_kms"], dtype=float)
    km = g["korsaga_meta"]
    h_kpc, LD = km["h_kpc"], km["LD_1e8Lsun"] * 1e8
    re_kpc, LB = km["re_kpc"], km["LB_1e8Lsun"] * 1e8
    # Bell & de Jong (2001) B-band M/L prior from (B-V): log10(M/L_B) = -0.942 + 1.737*(B-V) (clamped [0.3, 4.0])
    bv = min(max(km["B_minus_V"], 0.30), 0.95)
    logML0 = math.log10(min(max(10.0 ** (-0.942 + 1.737 * bv), 0.35), 4.0))

    v2_disk_unit = freeman_disk_v2(r, LD, h_kpc)
    v2_bul_unit = hernquist_v2(r, LB, re_kpc)

    best_obj, best_x = 1e30, np.array([11.8, 0.90, logML0])
    for lM in [11.0, 11.7, 12.3, 12.8]:
        lc = dm14_log10_c200(lM)
        v2b = (10.0**logML0) * (v2_disk_unit + 1.2 * v2_bul_unit)
        _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
        if st == 0 and abs(tr - 10.0) < 1e-4:
            cd = float(np.sum(((vt - vobs) / ev) ** 2))
            if cd < best_obj:
                best_obj, best_x = cd, np.array([lM, lc, logML0])

    def obj(x):
        lM, lc, lML = float(x[0]), float(x[1]), float(x[2])
        if not (9.5 <= lM <= 13.8 and 0.25 <= lc <= 1.70 and -0.8 <= lML <= 0.9):
            return 1e12
        v2b = (10.0**lML) * (v2_disk_unit + 1.2 * v2_bul_unit)
        _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
        if st != 0 or abs(tr - 10.0) > 1e-4 or not np.all(np.isfinite(vt)):
            return 1e11
        cd = float(np.sum(((vt - vobs) / ev) ** 2))
        cp = ((lc - dm14_log10_c200(lM)) / 0.11) ** 2 + ((lML - logML0) / 0.15) ** 2
        return cd + cp

    opt = minimize(obj, best_x, method="Nelder-Mead", options={"xatol": 8e-3, "fatol": 8e-2, "maxiter": 85})
    lM, lc, lML = float(opt.x[0]), float(opt.x[1]), float(opt.x[2])
    v2b = (10.0**lML) * (v2_disk_unit + 1.2 * v2_bul_unit)
    _, vt, st, tr, hse, dm, de = eval_halo_v(f_sidm, 10.0**lM, 10.0**lc, r, v2b, gnedin_cdm, n_shells)
    cd = float(np.sum(((vt - vobs) / ev) ** 2))
    cp = float(((lc - dm14_log10_c200(lM)) / 0.11) ** 2 + ((lML - logML0) / 0.15) ** 2)
    ok_num = bool(st == 0 and abs(tr - 10.0) < 1e-4 and hse < 1e-4 and de < 1e-3 and np.all(np.isfinite(vt)))
    return {
        "galaxy": g["galaxy"], "n_pts": int(len(r)), "Vmax_kms": g["epinat_meta"]["Vmax_kms"],
        "log10_M200": lM, "log10_c200": lc, "log10_ML_B": lML, "log10_ML_B_prior": logML0,
        "chi2_data": cd, "chi2_prior": cp, "chi2_total": cd + cp,
        "status": st, "t_reached_Gyr": tr, "hse_res": hse, "mass_err": dm, "energy_err": de, "num_certified": ok_num,
    }


def summarize_pop(rows: list[dict]) -> dict:
    n = len(rows)
    n_fail = sum(1 for r in rows if not r["num_certified"])
    return {
        "n_objects": n, "n_data_points": sum(r["n_pts"] for r in rows),
        "n_num_certified": n - n_fail, "n_failed": n_fail,
        "sum_chi2_data": float(sum(r["chi2_data"] for r in rows)),
        "sum_chi2_prior": float(sum(r["chi2_prior"] for r in rows)),
        "sum_chi2_total": float(sum(r["chi2_total"] for r in rows)),
        "median_chi2_data": float(np.median([r["chi2_data"] for r in rows])),
        "max_energy_err": float(max(r["energy_err"] for r in rows)),
    }


# =============================================================================
# 3D. MILKY WAY dSphs (4 Historical K17 + 8 Class 2 Disjoint with Gaia eDR3)
# =============================================================================
def run_dsph_suite(dsph_cat: dict) -> dict:
    empty = np.empty(0, dtype=float)
    branches = [("CDM", 0.00, False), ("CB75_circ", 0.75, False), ("CB80_circ", 0.80, False), ("CB80_Gnedin04", 0.80, True), ("CB90_circ", 0.90, False), ("CB100_circ", 1.00, False)]
    results = {"historical_K17": {}, "external_disjoint": {}}
    for grp in ["historical_K17", "external_disjoint"]:
        for bname, f_val, gned in branches:
            rows = []
            for d in dsph_cat[grp]:
                M200 = float(d["M200_prior_Msun"])
                c_med = 10.0 ** dm14_log10_c200(math.log10(M200))
                rh = float(d["r_half_3d_kpc"])
                vobs = float(d["V_obs_kms"])
                verr = float(d.get("V_err_with_aniso_kms", d.get("V_err_kms")))
                verr_stat = float(d.get("V_err_stat_kms", verr))
                rev = np.array([rh])
                m_med, v_med, st, tr, hse, dm, de = eval_halo_v(f_sidm=f_val, M200=M200, c200=c_med, r=rev, v2_bar=np.zeros(1), gnedin_cdm=gned, n_shells=112)
                # Concentration-scatter band (+/- 1 sigma = 0.11 dex -> 10^(+-0.11) = 0.776..1.288)
                _, v_lo, *_ = eval_halo_v(f_val, M200, c_med * (10.0**-0.11), rev, np.zeros(1), gned, 112)
                _, v_hi, *_ = eval_halo_v(f_val, M200, c_med * (10.0**+0.11), rev, np.zeros(1), gned, 112)
                # Marginalized over +/-1 sigma c200 scatter (adding half-band width in quadrature for honest scatter diagnostic)
                v_c_sig = 0.5 * abs(float(v_hi[0]) - float(v_lo[0]))
                chi2_med_tot = ((float(v_med[0]) - vobs) / verr) ** 2
                chi2_med_stat = ((float(v_med[0]) - vobs) / verr_stat) ** 2
                chi2_with_c_scatter = ((float(v_med[0]) - vobs) / math.hypot(verr, v_c_sig)) ** 2
                rows.append({
                    "system": d["system"], "tidal_flag": d["tidal_flag"], "r_peri_kpc": d.get("r_peri_Gaia_eDR3_kpc", d.get("r_peri_kpc")),
                    "V_obs_kms": vobs, "V_err_tot_kms": verr, "V_pred_median_kms": float(v_med[0]),
                    "V_pred_c1sig_band_kms": [float(v_lo[0]), float(v_hi[0])],
                    "chi2_median_aniso": chi2_med_tot, "chi2_median_stat": chi2_med_stat,
                    "chi2_with_c_scatter": chi2_with_c_scatter,
                    "status": st, "energy_err": de, "num_certified": bool(st == 0 and abs(tr - 10.0) < 1e-4 and de < 1e-3),
                })
            # Stratify outer-halo weak-tides vs inner-halo tidally active
            outer = [r for r in rows if "outer_halo" in r["tidal_flag"]]
            inner = [r for r in rows if "outer_halo" not in r["tidal_flag"]]
            results[grp][bname] = {
                "n_systems": len(rows),
                "sum_chi2_median_aniso": float(sum(r["chi2_median_aniso"] for r in rows)),
                "sum_chi2_with_c_scatter": float(sum(r["chi2_with_c_scatter"] for r in rows)),
                "outer_halo_weak_tides_chi2": float(sum(r["chi2_median_aniso"] for r in outer)),
                "inner_halo_tidal_chi2": float(sum(r["chi2_median_aniso"] for r in inner)),
                "systems": rows,
            }
    return results


# =============================================================================
# 3E. NEWMAN+2013 CLUSTERS & NEWMAN+2015 GALAXY GROUPS (STRICTLY SEPARATED!)
# =============================================================================
def run_groups_and_clusters(cl_cat: dict) -> dict:
    branches = [("CDM", 0.00, False), ("CB75_circ", 0.75, False), ("CB80_circ", 0.80, False), ("CB80_Gnedin04", 0.80, True), ("CB90_circ", 0.90, False), ("CB100_circ", 1.00, False)]

    # 1. Newman et al. (2013, ApJ 765, 25): 7 massive relaxed clusters (5 Class 2 disjoint + 2 Class 1 overlap)
    n13_out = {}
    for bname, f_val, gned in branches:
        rows = []
        for c in cl_cat["Newman2013_clusters"]:
            M200 = c["M200_1e14"] * 1e14
            c200 = c["c200_NFW"]
            R200 = (3.0 * M200 / (800.0 * math.pi * RHO_CRIT)) ** (1.0 / 3.0)
            # Evaluate on dense log radial grid covering [0.002 r200, 0.5 r200] (inner slope window is [0.003, 0.03] r200!)
            r_grid = np.geomspace(0.002 * R200, 0.5 * R200, 40)
            Mstar = 10.0 ** c["logMstar_Salp"]
            v2_bcg = hernquist_v2(r_grid, Mstar, c["Re_BCG_kpc"])
            # Cosmic age at z ~ 0.25 is ~10.5 Gyr -> use t_age = 10.0 Gyr (consistent with pre-registration!)
            m_dm, _, st, tr, hse, dm, de = eval_halo_v(f_val, M200, c200, r_grid, v2_bcg, gned, 112, age_Gyr=10.0)
            # Compute local 3D DM density rho_DM(r) = (1/(4 pi r^2)) dM_DM/dr & total density rho_tot(r)
            dr = np.gradient(r_grid)
            rho_dm = np.maximum(np.gradient(m_dm, r_grid) / (4.0 * math.pi * r_grid**2), 1e-10)
            m_star_enc = Mstar * (r_grid**2) / ((r_grid + c["Re_BCG_kpc"] / 1.8153) ** 2)
            rho_tot = np.maximum(np.gradient(m_dm + m_star_enc, r_grid) / (4.0 * math.pi * r_grid**2), 1e-10)
            # Fit inner DM slope beta_DM over Newman+13 window [0.003, 0.03] r200:
            mask_in = (r_grid >= 0.003 * R200) & (r_grid <= 0.03 * R200)
            beta_pred = float(-np.polyfit(np.log(r_grid[mask_in]), np.log(rho_dm[mask_in]), 1)[0])
            # Fit total slope gamma_tot around BCG Re ([0.3 Re, 2.0 Re]):
            mask_re = (r_grid >= 0.3 * c["Re_BCG_kpc"]) & (r_grid <= 2.0 * c["Re_BCG_kpc"])
            gamma_pred = float(-np.polyfit(np.log(r_grid[mask_re]), np.log(rho_tot[mask_re]), 1)[0])
            chi2_beta = ((beta_pred - c["beta_DM_obs"]) / c["beta_DM_err"]) ** 2
            chi2_gamma = ((gamma_pred - c["gamma_tot_obs"]) / c["gamma_tot_err"]) ** 2
            rows.append({
                "name": c["name"], "exposure": c["exposure"],
                "beta_DM_obs": c["beta_DM_obs"], "beta_DM_err": c["beta_DM_err"], "beta_DM_pred": beta_pred, "chi2_beta": chi2_beta,
                "gamma_tot_obs": c["gamma_tot_obs"], "gamma_tot_err": c["gamma_tot_err"], "gamma_tot_pred": gamma_pred, "chi2_gamma": chi2_gamma,
                "status": st, "energy_err": de, "num_certified": bool(st == 0 and abs(tr - 10.0) < 1e-4 and de < 1e-3),
            })
        disj = [r for r in rows if r["exposure"] == "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"]
        n13_out[bname] = {
            "n_disjoint": len(disj), "n_total": len(rows),
            "disjoint_mean_beta_DM_pred": float(np.mean([r["beta_DM_pred"] for r in disj])),
            "disjoint_mean_beta_DM_obs": float(np.mean([r["beta_DM_obs"] for r in disj])),
            "disjoint_sum_chi2_beta": float(sum(r["chi2_beta"] for r in disj)),
            "disjoint_sum_chi2_gamma": float(sum(r["chi2_gamma"] for r in disj)),
            "all7_sum_chi2_beta": float(sum(r["chi2_beta"] for r in rows)),
            "max_energy_err": float(max(r["energy_err"] for r in rows)),
            "clusters": rows,
        }

    # 2. Newman et al. (2015, ApJ 814, 26): 10 Class 2 disjoint galaxy-group strong lenses
    n15_out = {}
    for bname, f_val, gned in branches:
        rows = []
        for g in cl_cat["Newman2015_groups"]:
            M200 = 10.0 ** g["logM200"]
            c200 = 10.0 ** dm14_log10_c200(g["logM200"], z=g["z"])
            R200 = (3.0 * M200 / (800.0 * math.pi * RHO_CRIT)) ** (1.0 / 3.0)
            r_grid = np.geomspace(max(0.15 * g["Re_kpc"], 1.5), 0.5 * R200, 40)
            Mstar = 10.0 ** g["logMstar_Salp"]
            v2_bgg = hernquist_v2(r_grid, Mstar, g["Re_kpc"])
            m_dm, _, st, tr, hse, dm, de = eval_halo_v(f_val, M200, c200, r_grid, v2_bgg, gned, 112, age_Gyr=9.0)
            m_star_enc = Mstar * (r_grid**2) / ((r_grid + g["Re_kpc"] / 1.8153) ** 2)
            rho_tot = np.maximum(np.gradient(m_dm + m_star_enc, r_grid) / (4.0 * math.pi * r_grid**2), 1e-10)
            mask_re = (r_grid >= 0.3 * g["Re_kpc"]) & (r_grid <= 2.0 * g["Re_kpc"])
            gamma_pred = float(-np.polyfit(np.log(r_grid[mask_re]), np.log(rho_tot[mask_re]), 1)[0])
            # 3D stellar fraction at Re (approximate proxy for 2D aperture f_* within ~Re):
            idx_re = int(np.argmin(np.abs(r_grid - g["Re_kpc"])))
            fstar_pred = float(m_star_enc[idx_re] / (m_star_enc[idx_re] + m_dm[idx_re]))
            chi2_gam = ((gamma_pred - g["gamma_tot_obs"]) / g["gamma_tot_err"]) ** 2
            rows.append({
                "name": g["name"], "gamma_tot_obs": g["gamma_tot_obs"], "gamma_tot_err": g["gamma_tot_err"],
                "gamma_tot_pred": gamma_pred, "chi2_gamma": chi2_gam,
                "fstar_obs": g["fstar_2D_obs"], "fstar_3D_Re_pred": fstar_pred,
                "status": st, "energy_err": de, "num_certified": bool(st == 0 and abs(tr - 9.0) < 1e-4 and de < 1e-3),
            })
        n15_out[bname] = {
            "n_groups": len(rows),
            "mean_gamma_tot_pred": float(np.mean([r["gamma_tot_pred"] for r in rows])),
            "mean_gamma_tot_obs": float(np.mean([r["gamma_tot_obs"] for r in rows])),
            "sum_chi2_gamma": float(sum(r["chi2_gamma"] for r in rows)),
            "max_energy_err": float(max(r["energy_err"] for r in rows)),
            "groups": rows,
        }
    return {"Newman2013_clusters": n13_out, "Newman2015_groups": n15_out}


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("PHASES 3B-3E — EXTERNAL GALACTIC, dSph, GROUP & CLUSTER VALIDATION")
    print("=" * 78)

    lt_raw = json.loads((PARSED / "little_things_disjoint.json").read_text())
    lt_gals = [g for g in lt_raw["disjoint_galaxies"] if g["quality_pass"]]
    gh_raw = json.loads((PARSED / "ghasp_disjoint_spirals.json").read_text())
    gh_gals = gh_raw["disjoint_massive_spirals"]
    dsph_cat = json.loads((PARSED / "mw_dsphs_catalog.json").read_text())
    cl_cat = json.loads((PARSED / "newman_groups_clusters.json").read_text())

    branches = [
        ("CDM", 0.00, False),
        ("CB75_circ", 0.75, False),
        ("CB80_circ", 0.80, False),
        ("CB80_Gnedin04", 0.80, True),
        ("CB90_circ", 0.90, False),
        ("CB100_circ", 1.00, False),
    ]

    # 3B. LITTLE THINGS (17 Class 2 disjoint dwarf irregulars)
    lt_recs, lt_sum = {}, {}
    with mp.Pool(processes=6) as pool:
        for bname, f_val, gned in branches:
            tb = time.time()
            rows = []
            acc_cd, acc_cp = 0.0, 0.0
            for idx, res in enumerate(pool.imap(fit_lt_galaxy, [(g, f_val, gned, 112) for g in lt_gals]), 1):
                rows.append(res)
                acc_cd += res["chi2_data"]
                acc_cp += res["chi2_prior"]
                if idx == len(lt_gals) or idx % 6 == 0:
                    print(f"  [LT-17   | {bname:13s}] {idx:2d}/{len(lt_gals)} | last={res['galaxy']:9s} st={res['status']} dE={res['energy_err']:.1e} | "
                          f"cum chi2_data={acc_cd:7.1f}, prior={acc_cp:5.1f} | {time.time()-tb:.1f}s", flush=True)
            lt_recs[bname] = rows
            lt_sum[bname] = summarize_pop(rows)

    # 3C. GHASP (47 Class 2 disjoint massive spirals)
    gh_recs, gh_sum = {}, {}
    with mp.Pool(processes=6) as pool:
        for bname, f_val, gned in branches:
            tb = time.time()
            rows = []
            acc_cd, acc_cp = 0.0, 0.0
            for idx, res in enumerate(pool.imap(fit_ghasp_galaxy, [(g, f_val, gned, 112) for g in gh_gals]), 1):
                rows.append(res)
                acc_cd += res["chi2_data"]
                acc_cp += res["chi2_prior"]
                if idx == len(gh_gals) or idx % 16 == 0:
                    print(f"  [GHASP-47| {bname:13s}] {idx:2d}/{len(gh_gals)} | last={res['galaxy']:9s} st={res['status']} dE={res['energy_err']:.1e} | "
                          f"cum chi2_data={acc_cd:8.1f}, prior={acc_cp:6.1f} | {time.time()-tb:.1f}s", flush=True)
            gh_recs[bname] = rows
            gh_sum[bname] = summarize_pop(rows)

    # 3D. MW dSphs
    dsph_res = run_dsph_suite(dsph_cat)
    for grp in ["historical_K17", "external_disjoint"]:
        print(f"  [dSph {grp:17s}] CDM={dsph_res[grp]['CDM']['sum_chi2_median_aniso']:.2f}, "
              f"CB80_circ={dsph_res[grp]['CB80_circ']['sum_chi2_median_aniso']:.2f} "
              f"(c-scatter={dsph_res[grp]['CB80_circ']['sum_chi2_with_c_scatter']:.2f}), "
              f"CB80_Gnedin04={dsph_res[grp]['CB80_Gnedin04']['sum_chi2_median_aniso']:.2f}")

    # 3E. Groups & Clusters (separate datasets!)
    cl_res = run_groups_and_clusters(cl_cat)
    n13, n15 = cl_res["Newman2013_clusters"], cl_res["Newman2015_groups"]
    print(f"  [Newman+13 Disjoint-5] obs <beta>={n13['CDM']['disjoint_mean_beta_DM_obs']:.3f} | "
          f"CDM <beta>={n13['CDM']['disjoint_mean_beta_DM_pred']:.3f} (chi2={n13['CDM']['disjoint_sum_chi2_beta']:.2f}) | "
          f"CB80_circ <beta>={n13['CB80_circ']['disjoint_mean_beta_DM_pred']:.3f} (chi2={n13['CB80_circ']['disjoint_sum_chi2_beta']:.2f}) | "
          f"CB80_Gned <beta>={n13['CB80_Gnedin04']['disjoint_mean_beta_DM_pred']:.3f} (chi2={n13['CB80_Gnedin04']['disjoint_sum_chi2_beta']:.2f})")
    print(f"  [Newman+15 Groups-10 ] obs <gamma>={n15['CDM']['mean_gamma_tot_obs']:.3f} | "
          f"CDM <gamma>={n15['CDM']['mean_gamma_tot_pred']:.3f} (chi2={n15['CDM']['sum_chi2_gamma']:.2f}) | "
          f"CB80_circ <gamma>={n15['CB80_circ']['mean_gamma_tot_pred']:.3f} (chi2={n15['CB80_circ']['sum_chi2_gamma']:.2f})")

    # N=224 convergence subset on 5 LITTLE THINGS dwarfs + 5 GHASP spirals (CB80_circ)
    conv_ext = []
    for g in lt_gals[:5]:
        r112 = [r for r in lt_recs["CB80_circ"] if r["galaxy"] == g["galaxy"]][0]
        r_arr, v2b = np.asarray(g["r_kpc"]), np.asarray(g["v2bar_kms2"])
        _, v112, _, _, _, _, de1 = eval_halo_v(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 112)
        _, v224, st2, _, _, _, de2 = eval_halo_v(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 224)
        conv_ext.append({"dataset": "LITTLE_THINGS", "galaxy": g["galaxy"], "max_rel_dV": float(np.max(np.abs(v224 - v112) / np.maximum(v112, 1.0))), "dE_N224": de2, "status_N224": st2})
    for g in gh_gals[:5]:
        r112 = [r for r in gh_recs["CB80_circ"] if r["galaxy"] == g["galaxy"]][0]
        r_arr = np.asarray(g["r_kpc"])
        km = g["korsaga_meta"]
        v2b = (10.0**r112["log10_ML_B"]) * (freeman_disk_v2(r_arr, km["LD_1e8Lsun"] * 1e8, km["h_kpc"]) + 1.2 * hernquist_v2(r_arr, km["LB_1e8Lsun"] * 1e8, km["re_kpc"]))
        _, v112, _, _, _, _, de1 = eval_halo_v(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 112)
        _, v224, st2, _, _, _, de2 = eval_halo_v(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 224)
        conv_ext.append({"dataset": "GHASP", "galaxy": g["galaxy"], "max_rel_dV": float(np.max(np.abs(v224 - v112) / np.maximum(v112, 1.0))), "dE_N224": de2, "status_N224": st2})

    # Bootstrap 95% CIs on external Class 2 comparisons (CB80_circ vs CDM):
    rng = np.random.default_rng(20261208)
    def boot_cmp(r_cb, r_cdm):
        d = np.array([r_cb[i]["chi2_data"] - r_cdm[i]["chi2_data"] for i in range(len(r_cb))])
        bs = [float(np.sum(rng.choice(d, size=len(d), replace=True))) for _ in range(2000)]
        return {
            "Delta_chi2_data_CB80_minus_CDM": float(np.sum(d)),
            "bootstrap_95pct_CI": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            "fraction_improved": float(np.mean(d < 0.0)),
            "median_Delta_chi2": float(np.median(d)),
        }

    out = {
        "phase": "PHASES_3B_TO_3E_EXTERNAL_VALIDATION_SUITE",
        "LITTLE_THINGS_17_summary": lt_sum,
        "LITTLE_THINGS_CB80_vs_CDM_bootstrap": boot_cmp(lt_recs["CB80_circ"], lt_recs["CDM"]),
        "GHASP_47_summary": gh_sum,
        "GHASP_CB80_vs_CDM_bootstrap": boot_cmp(gh_recs["CB80_circ"], gh_recs["CDM"]),
        "MW_dSphs_results": dsph_res,
        "Newman2013_clusters_and_Newman2015_groups": cl_res,
        "N224_convergence_subset": conv_ext,
        "LITTLE_THINGS_per_galaxy": lt_recs,
        "GHASP_per_galaxy": gh_recs,
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = ROOT / "results/P3B_E_EXTERNAL_VALIDATION_SUITE.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[SAVED] {out_path} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
