#!/usr/bin/env python3
"""
KANON Paper III — Phase 3A: Historical SPARC 131-Galaxy Matched-Nuisance Regression
===================================================================================
Uses the ACTUAL CB6D two-component gravothermal solver (evolve_cb6d_halo, dense
80-pt Numerov -> 100-pt LMFP/SMFP table) across all 5 predefined branches:
  CDM (f=0.00), CB75 (f=0.75), CB80 (f=0.80, primary), CB90 (f=0.90), CB100 (f=1.00)
under TWO strictly matched protocols (gas NEVER rescaled!):
  - Protocol A: Fixed fiducial baryons (Ups_d=0.5, Ups_b=0.7, gas=1.0), DM14 c(M) prior.
  - Protocol B: Matched Li+18 nuisances (Ups_d, Ups_b, D_fac, Inc with identical Gaussian
    priors across all 5 branches; gas strictly unscaled).
Evaluates BOTH circular-action and Gnedin et al. (2004) adiabatic CDM responses, enforces
fail-closed status/age/positivity/dE/E<1e-3, reports chi2_data strictly separately from
chi2_prior, runs an N=224 convergence subset on 10 galaxies, and preserves the historical
K14B static-profile negative result.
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

ROOT = Path(__file__).resolve().parent.parent
RESEARCH = ROOT.parent
CB6_SRC = RESEARCH / "KANON_PAPER3_CB6_CLOSURE/src"
K16_DIR = RESEARCH / "KANON_REFEREE_CLOSURE_AND_K15_CERT/KANON_K16_MATCHED_FULL_SPARC_COMPARISON"
SPARC_ROTMOD = Path("/home/unbinder/projects/MODEL184_current_research/galaxy_program/MINIMAL_GAUGE_SPARC_BLIND_20260924/sparc_data/rotmod")
SPARC_TABLE1 = Path("/home/unbinder/projects/MODEL184_current_research/galaxy_program/MINIMAL_GAUGE_SPARC_BLIND_20260924/sparc_data/Table1.mrt")
TRANS_CACHE = ROOT / "data/cb6d_dense_transport_cache.npz"

sys.path.insert(0, str(CB6_SRC))
import cb6d_dense_transport_and_halo_validation as cb6d

G_ASTRO = cb6d.G_ASTRO
RHO_CRIT = cb6d.RHO_CRIT
CM2_G_TO_KPC2_MSUN = cb6d.CM2_G_TO_KPC2_MSUN

# Load dense transport table once globally for worker inheritance
_TR = np.load(TRANS_CACHE)
LOG_V1D = np.log(_TR["v1d_grid"])
LOG_SMFP = np.log(_TR["smfp_grid"] * CM2_G_TO_KPC2_MSUN)
LOG_LMFP = np.log(_TR["lmfp_grid"] * CM2_G_TO_KPC2_MSUN)


def dm14_log10_c200(log10_M200: float) -> float:
    # Dutton & Maccio (2014) Planck cosmology z=0 median concentration: log10 c200 = 0.905 - 0.101 * log10(M200 / (1e12 h^-1))
    # With h = 0.674 -> 1e12 / 0.674 = 1.48368e12 -> log10 = 12.17134
    return 0.905 - 0.101 * (log10_M200 - 12.17134)


def nfw_m_enc(M200: float, c200: float, r: np.ndarray) -> np.ndarray:
    R200 = (3.0 * M200 / (800.0 * math.pi * RHO_CRIT)) ** (1.0 / 3.0)
    rs = R200 / c200
    gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
    y = r / rs
    return M200 * (np.log(1.0 + y) - y / (1.0 + y)) / gc


def parse_sparc_table1() -> dict:
    meta = {}
    lines = SPARC_TABLE1.read_text().splitlines()
    # Find start of data after last '---' separator line
    start = 0
    for idx, ln in enumerate(lines):
        if ln.startswith("---"):
            start = idx + 1
    for ln in lines[start:]:
        s = ln.strip()
        if not s:
            continue
        p = s.split()
        if len(p) < 10:
            continue
        name = p[0]
        try:
            D, eD, Inc, eInc = float(p[2]), float(p[3]), float(p[5]), float(p[6])
            meta[name] = {"D_Mpc": D, "e_D_Mpc": max(eD, 0.05 * D), "Inc_deg": Inc, "e_Inc_deg": max(eInc, 3.0)}
        except ValueError:
            continue
    return meta


def load_sparc_131() -> list[dict]:
    k16_rec = json.loads((K16_DIR / "KANON_K16_PER_GALAXY_RECORDS.json").read_text())
    t1 = parse_sparc_table1()
    gals = []
    for name in sorted(k16_rec):
        info = k16_rec[name]
        if not info.get("in_131", False):
            continue
        dat_path = SPARC_ROTMOD / f"{name}_rotmod.dat"
        if not dat_path.is_file():
            dat_path = SPARC_ROTMOD / f"{name}.dat"
        rows = []
        for ln in dat_path.read_text().splitlines():
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([float(x) for x in s.split()[:6]])
        arr = np.asarray(rows, dtype=float)
        r, vobs, ev = arr[:, 0], arr[:, 1], np.maximum(arr[:, 2], 1.0)
        vgas, vdisk, vbul = arr[:, 3], arr[:, 4], arr[:, 5]
        has_bulge = bool(np.max(np.abs(vbul)) > 1e-3)
        m_t1 = t1.get(name, {"D_Mpc": 10.0, "e_D_Mpc": 1.0, "Inc_deg": 60.0, "e_Inc_deg": 5.0})
        # Seed from K16 NFW to start ALL 5 branches from the exact same physical neighborhood!
        nfw_seed = info.get("Protocol_A_fixed_baryons", {}).get("NFW", {})
        logM_seed = math.log10(max(float(nfw_seed.get("M200", 1e11)), 1e8))
        logc_seed = math.log10(max(float(nfw_seed.get("c200", 10.0)), 2.0))
        gals.append({
            "galaxy": name, "split": info.get("split", "unknown"), "sb_class": info.get("sb_class", "unknown"),
            "r": r, "vobs": vobs, "ev": ev, "vgas": vgas, "vdisk": vdisk, "vbul": vbul,
            "has_bulge": has_bulge, "meta": m_t1,
            "seed_logM": min(max(logM_seed, 8.5), 13.5), "seed_logc": min(max(logc_seed, 0.3), 1.6),
            "k16_ref": info.get("Protocol_A_fixed_baryons", {}),
        })
    return gals


def eval_branch_profile(f_sidm: float, M200: float, c200: float, r: np.ndarray, v2_bar: np.ndarray, gnedin_cdm: bool = False, n_shells: int = 112):
    if f_sidm <= 0.0:
        m_enc = nfw_m_enc(M200, c200, r)
        v_tot = np.sqrt(np.maximum(v2_bar + G_ASTRO * m_enc / r, 0.0))
        return v_tot, 0, 10.0, 0.0, 0.0, 0.0
    res = cb6d.evolve_cb6d_halo(
        M200, c200, f_sidm, r, np.maximum(v2_bar, 0.0), r,
        LOG_V1D, LOG_SMFP, LOG_LMFP, -1.0, 0.5, 10.0, n_shells, 0.5,
        adiabatic_cdm=True, gnedin_cdm=gnedin_cdm, zero_conduction=False, max_steps=6000,
    )
    m_enc, status, t_reach, hse, cdm_r, dM_err, dE_err, n_acc, n_rej = res
    v_tot = np.sqrt(np.maximum(v2_bar + G_ASTRO * m_enc / r, 0.0))
    return v_tot, int(status), float(t_reach), float(hse), float(dM_err), float(dE_err)


def fit_single_galaxy_protocol_A(args):
    gal, f_sidm, gnedin_cdm, n_shells = args
    r, vobs, ev = gal["r"], gal["vobs"], gal["ev"]
    v2_bar = np.sign(gal["vgas"]) * (gal["vgas"] ** 2) + 0.5 * np.sign(gal["vdisk"]) * (gal["vdisk"] ** 2) + 0.7 * np.sign(gal["vbul"]) * (gal["vbul"] ** 2)

    # First coarse grid around seed + DM14 median to avoid local minima identically across ALL branches!
    best_obj = 1e30
    best_x = np.array([gal["seed_logM"], gal["seed_logc"]])
    for dM in [-0.4, 0.0, 0.4]:
        lM = min(max(gal["seed_logM"] + dM, 8.2), 13.8)
        lc = min(max(dm14_log10_c200(lM), 0.35), 1.55)
        vt, st, tr, hse, dm, de = eval_branch_profile(f_sidm, 10.0**lM, 10.0**lc, r, v2_bar, gnedin_cdm, n_shells)
        if st == 0 and abs(tr - 10.0) < 1e-4 and np.all(np.isfinite(vt)):
            c_dat = float(np.sum(((vt - vobs) / ev) ** 2))
            c_pri = ((lc - dm14_log10_c200(lM)) / 0.11) ** 2
            if c_dat + c_pri < best_obj:
                best_obj = c_dat + c_pri
                best_x = np.array([lM, lc])

    def objective(x):
        lM, lc = float(x[0]), float(x[1])
        if not (8.0 <= lM <= 14.0 and 0.20 <= lc <= 1.80):
            return 1e12 + 1e6 * (abs(lM - 11.0) + abs(lc - 1.0))
        vt, st, tr, hse, dm, de = eval_branch_profile(f_sidm, 10.0**lM, 10.0**lc, r, v2_bar, gnedin_cdm, n_shells)
        if st != 0 or abs(tr - 10.0) > 1e-4 or not np.all(np.isfinite(vt)):
            return 1e11
        c_dat = float(np.sum(((vt - vobs) / ev) ** 2))
        c_pri = ((lc - dm14_log10_c200(lM)) / 0.11) ** 2
        return c_dat + c_pri

    opt = minimize(objective, best_x, method="Nelder-Mead", options={"xatol": 5e-3, "fatol": 5e-2, "maxiter": 65})
    lM, lc = float(opt.x[0]), float(opt.x[1])
    vt, st, tr, hse, dm, de = eval_branch_profile(f_sidm, 10.0**lM, 10.0**lc, r, v2_bar, gnedin_cdm, n_shells)
    ok_num = bool(st == 0 and abs(tr - 10.0) < 1e-4 and hse < 1e-4 and de < 1e-3 and np.all(np.isfinite(vt)))
    c_dat = float(np.sum(((vt - vobs) / ev) ** 2))
    c_pri = float(((lc - dm14_log10_c200(lM)) / 0.11) ** 2)
    return {
        "galaxy": gal["galaxy"], "split": gal["split"], "sb_class": gal["sb_class"], "n_pts": int(len(r)),
        "log10_M200": lM, "log10_c200": lc, "chi2_data": c_dat, "chi2_prior": c_pri, "chi2_total": c_dat + c_pri,
        "status": st, "t_reached_Gyr": tr, "hse_res": hse, "mass_err": dm, "energy_err": de, "num_certified": ok_num,
    }


def fit_single_galaxy_protocol_B(args):
    """Protocol B: Matched Li+18 Gaussian nuisances (Ups_d, Ups_b, D_fac, Inc); gas STRICTLY UNSCALED!"""
    gal, f_sidm, gnedin_cdm, seed_A = args
    r0, vobs0, ev0 = gal["r"], gal["vobs"], gal["ev"]
    vgas0, vdisk0, vbul0 = gal["vgas"], gal["vdisk"], gal["vbul"]
    m = gal["meta"]
    D0, eD0, inc0, eInc0 = m["D_Mpc"], max(m["e_D_Mpc"], 0.05 * m["D_Mpc"]), m["Inc_deg"], max(m["e_Inc_deg"], 1.0)
    sin_i0 = math.sin(math.radians(inc0))
    has_b = gal["has_bulge"]

    inc_init = min(max(inc0, 16.0), 88.5)
    x0 = [seed_A["log10_M200"], seed_A["log10_c200"], 0.50, 1.00, inc_init] + ([0.70] if has_b else [])

    def eval_B(x):
        lM, lc, ud, dfac, inc_d = float(x[0]), float(x[1]), float(x[2]), float(x[3]), float(x[4])
        ub = float(x[5]) if has_b else 0.70
        if not (8.0 <= lM <= 14.0 and 0.20 <= lc <= 1.80 and 0.15 <= ud <= 1.20 and 0.5 <= dfac <= 1.6 and 15.0 <= inc_d <= 90.0 and 0.2 <= ub <= 1.5):
            return 1e12, 1e12, 0.0, 2, 0.0, 1.0, 1.0, 1.0
        # Standard Li+18 distance & inclination scaling (gas STRICTLY UNSCALED relative to D_fac^0.5!):
        r = r0 * dfac
        s_rat = sin_i0 / math.sin(math.radians(inc_d))
        vobs = vobs0 * s_rat
        ev = ev0 * s_rat
        # Baryon velocities scale as sqrt(D_fac); gas has Ups_gas == 1.0 ALWAYS!
        v2_bar = dfac * (np.sign(vgas0) * (vgas0**2) + ud * np.sign(vdisk0) * (vdisk0**2) + ub * np.sign(vbul0) * (vbul0**2))
        vt, st, tr, hse, dm, de = eval_branch_profile(f_sidm, 10.0**lM, 10.0**lc, r, v2_bar, gnedin_cdm, 112)
        if st != 0 or abs(tr - 10.0) > 1e-4 or not np.all(np.isfinite(vt)):
            return 1e11, 1e11, 0.0, st, tr, hse, dm, de
        c_dat = float(np.sum(((vt - vobs) / ev) ** 2))
        c_pri = (
            ((lc - dm14_log10_c200(lM)) / 0.11) ** 2
            + ((ud - 0.50) / 0.125) ** 2
            + ((dfac - 1.0) / (eD0 / D0)) ** 2
            + ((inc_d - inc0) / eInc0) ** 2
            + (((ub - 0.70) / 0.175) ** 2 if has_b else 0.0)
        )
        return c_dat + c_pri, c_dat, c_pri, st, tr, hse, dm, de

    opt = minimize(lambda x: eval_B(x)[0], np.array(x0), method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-1, "maxiter": 110})
    ctot, cdat, cpri, st, tr, hse, dm, de = eval_B(opt.x)
    ok_num = bool(st == 0 and abs(tr - 10.0) < 1e-4 and hse < 1e-4 and de < 1e-3 and cdat < 1e10)
    return {
        "galaxy": gal["galaxy"], "split": gal["split"], "sb_class": gal["sb_class"], "n_pts": int(len(r0)),
        "log10_M200": float(opt.x[0]), "log10_c200": float(opt.x[1]),
        "Ups_disk": float(opt.x[2]), "D_fac": float(opt.x[3]), "Inc_deg": float(opt.x[4]),
        "Ups_bulge": float(opt.x[5]) if has_b else None,
        "chi2_data": cdat, "chi2_prior": cpri, "chi2_total": ctot,
        "status": st, "t_reached_Gyr": tr, "hse_res": hse, "mass_err": dm, "energy_err": de, "num_certified": ok_num,
    }


def summarize_branch(rows: list[dict]) -> dict:
    n = len(rows)
    n_pts = sum(r["n_pts"] for r in rows)
    n_fail = sum(1 for r in rows if not r["num_certified"])
    cd = [r["chi2_data"] for r in rows]
    cp = [r["chi2_prior"] for r in rows]
    ct = [r["chi2_total"] for r in rows]
    de = [r["energy_err"] for r in rows]
    return {
        "n_galaxies": n, "n_data_points": n_pts, "n_num_certified": n - n_fail, "n_failed": n_fail,
        "sum_chi2_data": float(sum(cd)), "sum_chi2_prior": float(sum(cp)), "sum_chi2_total": float(sum(ct)),
        "median_chi2_data_red": float(np.median([r["chi2_data"] / max(r["n_pts"] - 2, 1) for r in rows])),
        "max_energy_err": float(max(de)) if de else 0.0,
        "median_energy_err": float(np.median(de)) if de else 0.0,
        "split_train_chi2_data": float(sum(r["chi2_data"] for r in rows if r["split"] == "train")),
        "split_holdout_chi2_data": float(sum(r["chi2_data"] for r in rows if r["split"] == "holdout")),
    }


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("PHASE 3A — HISTORICAL SPARC 131-GALAXY MATCHED REGRESSION (CB6D SOLVER)")
    print("=" * 78)
    gals = load_sparc_131()
    print(f"Loaded {len(gals)} SPARC quality galaxies (N_pts = {sum(len(g['r']) for g in gals)})")

    branches_A = [
        ("CDM", 0.00, False),
        ("CB75_circ", 0.75, False),
        ("CB80_circ", 0.80, False),
        ("CB80_Gnedin04", 0.80, True),
        ("CB90_circ", 0.90, False),
        ("CB100_circ", 1.00, False),
    ]
    protA_records = {}
    protA_summary = {}
    with mp.Pool(processes=8) as pool:
        for bname, f_val, gned in branches_A:
            tb = time.time()
            tasks = [(g, f_val, gned, 112) for g in gals]
            rows = []
            acc_cd, acc_cp = 0.0, 0.0
            for idx, res in enumerate(pool.imap(fit_single_galaxy_protocol_A, tasks), 1):
                rows.append(res)
                acc_cd += res["chi2_data"]
                acc_cp += res["chi2_prior"]
                if idx % 35 == 0 or idx == len(gals):
                    print(f"  [SPARC-A | {bname:13s}] {idx:3d}/{len(gals)} | last={res['galaxy']:10s} st={res['status']} dE={res['energy_err']:.1e} | "
                          f"cum chi2_data={acc_cd:8.1f}, prior={acc_cp:6.1f} | {time.time()-tb:.1f}s", flush=True)
            protA_records[bname] = rows
            protA_summary[bname] = summarize_branch(rows)

    # Protocol B (matched Li+18 observational nuisances, gas strictly unscaled!) across ALL 5 branches + CB80 Gnedin04!
    protB_records = {}
    protB_summary = {}
    with mp.Pool(processes=8) as pool:
        for bname, f_val, gned in branches_A:
            tb = time.time()
            tasks = [(g, f_val, gned, protA_records[bname][i]) for i, g in enumerate(gals)]
            rows = []
            acc_cd, acc_cp = 0.0, 0.0
            for idx, res in enumerate(pool.imap(fit_single_galaxy_protocol_B, tasks), 1):
                rows.append(res)
                acc_cd += res["chi2_data"]
                acc_cp += res["chi2_prior"]
                if idx % 35 == 0 or idx == len(gals):
                    print(f"  [SPARC-B | {bname:13s}] {idx:3d}/{len(gals)} | last={res['galaxy']:10s} st={res['status']} dE={res['energy_err']:.1e} | "
                          f"cum chi2_data={acc_cd:8.1f}, prior={acc_cp:6.1f} | {time.time()-tb:.1f}s", flush=True)
            protB_records[bname] = rows
            protB_summary[bname] = summarize_branch(rows)

    # Stricter N=224 convergence subset on 10 representative SPARC galaxies for CB80_circ:
    subset_names = {"DDO154", "DDO168", "NGC2403", "NGC2841", "NGC3198", "NGC5055", "NGC6503", "UGC00128", "F568-3", "NGC2976"}
    sub_gals = [g for g in gals if g["galaxy"] in subset_names]
    conv_subset = []
    for g in sub_gals:
        r112 = [r for r in protA_records["CB80_circ"] if r["galaxy"] == g["galaxy"]][0]
        r_arr = g["r"]
        v2b = np.sign(g["vgas"]) * (g["vgas"] ** 2) + 0.5 * np.sign(g["vdisk"]) * (g["vdisk"] ** 2) + 0.7 * np.sign(g["vbul"]) * (g["vbul"] ** 2)
        v112, _, _, _, _, de112 = eval_branch_profile(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 112)
        v224, st2, tr2, h2, dm2, de224 = eval_branch_profile(0.80, 10.0**r112["log10_M200"], 10.0**r112["log10_c200"], r_arr, v2b, False, 224)
        max_dv = float(np.max(np.abs(v224 - v112) / np.maximum(v112, 1.0)))
        conv_subset.append({"galaxy": g["galaxy"], "max_rel_dV_N112_vs_N224": max_dv, "dE_N112": de112, "dE_N224": de224, "status_N224": st2})
    print(f"  [CONVERGENCE N=224] {len(conv_subset)} galaxies: max |dV/V| = {max(c['max_rel_dV_N112_vs_N224'] for c in conv_subset):.3e}, max dE_224 = {max(c['dE_N224'] for c in conv_subset):.2e}")

    # Bootstrap 95% CI on Delta chi2_data (CB80 - CDM) across 131 galaxies:
    rng = np.random.default_rng(20261208)
    boot_stats = {}
    for prot_name, rec_map in [("Protocol_A", protA_records), ("Protocol_B", protB_records)]:
        d_arr = np.array([rec_map["CB80_circ"][i]["chi2_data"] - rec_map["CDM"][i]["chi2_data"] for i in range(len(gals))])
        frac_imp = float(np.mean(d_arr < 0.0))
        boots = [float(np.sum(rng.choice(d_arr, size=len(d_arr), replace=True))) for _ in range(2000)]
        boot_stats[prot_name] = {
            "Delta_chi2_data_CB80_minus_CDM": float(np.sum(d_arr)),
            "bootstrap_95pct_CI": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
            "fraction_galaxies_improved_vs_CDM": frac_imp,
            "median_per_galaxy_Delta_chi2": float(np.median(d_arr)),
        }

    # Load preserved K14B negative static result from K16 summary
    k16_sum = json.loads((K16_DIR / "KANON_K16_MATCHED_FULL_SPARC_SUMMARY.json").read_text())

    out = {
        "phase": "PHASE_3A_SPARC_131_MATCHED_REGRESSION",
        "dataset_classification": "CLASS_1_HISTORICAL_CALIBRATION_REGRESSION (NON-BLIND)",
        "Protocol_A_summary": protA_summary,
        "Protocol_B_summary": protB_summary,
        "CB80_vs_CDM_bootstrap": boot_stats,
        "N224_convergence_subset": conv_subset,
        "preserved_K14B_static_vs_K15_negative_result": k16_sum.get("static_K14B_vs_dynamical_K15_comparison", {}),
        "Protocol_A_per_galaxy": protA_records,
        "Protocol_B_per_galaxy": protB_records,
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = ROOT / "results/P3A_SPARC_131_MATCHED_REGRESSION.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[SAVED] {out_path} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
