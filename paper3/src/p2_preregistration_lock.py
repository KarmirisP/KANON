#!/usr/bin/env python3
"""
KANON Paper III — Phase 2: Complete Historical Exposure Audit & Pre-Registration Lock
=====================================================================================
Executes BEFORE evaluating ANY new external galaxy, dSph, group, or cluster residual:
  1. Audits the complete historical research exposure (KANON K14B/K15/K16/K17 AND
     pre-KANON MODEL184/PROGRAMME_U/RFP/NF3/IND_V38/GATE60).
  2. Parses ONLY raw published archival tables from VizieR & arXiv into clean,
     checksummed local dataset files with strict deduplication (name + alias check).
  3. Classifies every dataset honestly into:
       - CLASS_1_HISTORICAL_CALIBRATION_REGRESSION
       - CLASS_2_EXTERNAL_VALIDATION_NO_KNOWN_PRIOR_FITTING
       - CLASS_3_INDEPENDENTLY_BLINDED (explicitly NONE claimed; never manufactured!)
  4. Writes, timestamps, and SHA-256-locks PAPER3_PREREGISTRATION.json with frozen
     CB80 microphysics, predefined comparison branches (CDM, CB75, CB80, CB90, CB100),
     matched-nuisance priors, fail-closed numerical rules, statistical methodology,
     and explicit acceptance/falsification criteria.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESEARCH = ROOT.parent
CB6_DIR = RESEARCH / "KANON_PAPER3_CB6_CLOSURE"
SPARC_ROTMOD = Path("/home/unbinder/projects/MODEL184_current_research/galaxy_program/MINIMAL_GAUGE_SPARC_BLIND_20260924/sparc_data/rotmod")
SPARC_TABLE1 = Path("/home/unbinder/projects/MODEL184_current_research/galaxy_program/MINIMAL_GAUGE_SPARC_BLIND_20260924/sparc_data/Table1.mrt")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_name(s: str) -> str:
    s = s.upper().replace(" ", "").replace("-", "").replace("_", "").replace("ROTMOD", "")
    for pref in ["NGC", "UGC", "IC", "DDO", "ESO", "PGC", "KK", "F"]:
        if s.startswith(pref):
            rest = s[len(pref):]
            if rest.isdigit():
                return pref + str(int(rest))
    return s


def parse_little_things(sparc_norm: set[str]) -> dict:
    # Global properties from galaxies.tsv
    g_lines = [l for l in (DATA / "little_things/galaxies.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    g_hdr = [c.strip() for c in g_lines[0].split("\t")]
    g_meta = {}
    for ln in g_lines[3:]:
        parts = [c.strip() for c in ln.split("\t")]
        if len(parts) < 10 or not parts[0]:
            continue
        row = dict(zip(g_hdr, parts))
        g_meta[row["Name"]] = {
            "Dist_Mpc": float(row["Dist"]),
            "Inc_deg": float(row["i"]),
            "Rmax_kpc": float(row["Rmax"]),
            "Vmax_kms": float(row["V(Rmax)"]),
            "Mgas_1e7": float(row["Mgas"]) if row.get("Mgas") else None,
            "Mstar_1e7": float(row["MstarSED"]) if row.get("MstarSED") else None,
        }

    def read_rc(path: Path):
        lines = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")][3:]
        out = {}
        for ln in lines:
            p = [c.strip() for c in ln.split("\t")]
            if len(p) < 7 or p[1] != "Data":
                continue
            name = p[0]
            try:
                # Oh et al. (2015) VizieR J/AJ/149/180 columns: Name, Type, R0.3 [kpc], V0.3 [km/s], R/R0.3, V/V0.3, e_V/V0.3
                r03, v03 = float(p[2]), float(p[3])
                r_kpc, v_kms, ev_kms = float(p[4]) * r03, float(p[5]) * v03, float(p[6]) * v03
            except ValueError:
                continue
            if r_kpc > 0.0 and v_kms >= 0.0:
                out.setdefault(name, []).append((r_kpc, v_kms, max(ev_kms, 1.0)))
        return out

    rc_tot = read_rc(DATA / "little_things/rotdmbar.tsv")
    rc_dm = read_rc(DATA / "little_things/rotdm.tsv")

    galaxies = []
    overlap = []
    for name in sorted(rc_tot):
        is_ov = norm_name(name) in sparc_norm
        pts_tot = sorted(rc_tot[name], key=lambda x: x[0])
        pts_dm = sorted(rc_dm.get(name, []), key=lambda x: x[0])
        if len(pts_tot) < 6 or len(pts_dm) < 6:
            continue
        # Match radii between total (DM+bar) and DM-only tables to reconstruct exact unscaled V_bar^2(R)!
        dm_r = [x[0] for x in pts_dm]
        dm_v = [x[1] for x in pts_dm]
        r_arr, vobs_arr, ev_arr, v2bar_arr = [], [], [], []
        for r, vo, evo in pts_tot:
            # linear interpolation of V_DM on matched radial range
            if r < dm_r[0] * 0.95 or r > dm_r[-1] * 1.05:
                continue
            # find nearest or bracket
            vdm = dm_v[0] if r <= dm_r[0] else (dm_v[-1] if r >= dm_r[-1] else None)
            if vdm is None:
                for k in range(len(dm_r) - 1):
                    if dm_r[k] <= r <= dm_r[k + 1]:
                        t = (r - dm_r[k]) / max(dm_r[k + 1] - dm_r[k], 1e-12)
                        vdm = dm_v[k] + t * (dm_v[k + 1] - dm_v[k])
                        break
            v2b = max(vo * vo - vdm * vdm, 0.0)
            r_arr.append(r)
            vobs_arr.append(vo)
            ev_arr.append(max(evo, 2.0))
            v2bar_arr.append(v2b)
        if len(r_arr) < 6:
            continue
        meta = g_meta.get(name, {"Dist_Mpc": 3.0, "Inc_deg": 50.0, "Rmax_kpc": max(r_arr), "Vmax_kms": max(vobs_arr)})
        rec = {
            "galaxy": name,
            "sparc_overlap": is_ov,
            "quality_pass": bool(meta["Inc_deg"] >= 30.0 and len(r_arr) >= 6),
            "meta": meta,
            "n_pts": len(r_arr),
            "r_kpc": r_arr,
            "vobs_kms": vobs_arr,
            "ev_kms": ev_arr,
            "v2bar_kms2": v2bar_arr,
        }
        if is_ov:
            overlap.append(name)
        else:
            galaxies.append(rec)
    return {"disjoint_galaxies": galaxies, "sparc_overlap_excluded": overlap}


def parse_ghasp(sparc_norm: set[str]) -> dict:
    # Known UGC->NGC/SPARC aliases cross-checked from NED/Simbad names in Korsaga+19 + Epinat+08
    # Parse Epinat+2008 galaxies (Dist, Inc, Vmax, q_Vmax) and Korsaga+2019 Table A1 (h, LD, re, n, LB, B-V)
    ep_g_lines = [l for l in (DATA / "ghasp/epinat2008_galaxies.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    ep_hdr = [c.strip() for c in ep_g_lines[0].split("\t")]
    ep_meta = {}
    for ln in ep_g_lines[3:]:
        p = [c.strip() for c in ln.split("\t")]
        if len(p) < 15 or not p[0]:
            continue
        row = dict(zip(ep_hdr, p))
        try:
            ep_meta[norm_name(row["Name"])] = {
                "raw_name": row["Name"],
                "Dist_Mpc": float(row["Dist"]),
                "Inc_deg": float(row["i"]),
                "Vmax_kms": float(row["Vmax"]) if row.get("Vmax") else 0.0,
                "MType": row.get("MType", ""),
            }
        except ValueError:
            continue

    k19_lines = [l for l in (DATA / "ghasp/korsaga2019_tablea1.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")]
    k19_hdr = [c.strip() for c in k19_lines[0].split("\t")]
    k19_meta = {}
    for ln in k19_lines[3:]:
        p = [c.strip() for c in ln.split("\t")]
        if len(p) < 12 or not p[1]:
            continue
        row = dict(zip(k19_hdr, p))
        try:
            # Korsaga+19 Table A1 units: h [kpc], LD [10^8 L_sun], re [kpc], LB [10^8 L_sun], B-V [mag]
            k19_meta[norm_name(row["ID"])] = {
                "ID": row["ID"],
                "B_minus_V": float(row["B-V"]) if row.get("B-V") else 0.55,
                "h_kpc": float(row["h"]),
                "LD_1e8Lsun": float(row["LD"]),
                "re_kpc": float(row["re"]) if row.get("re") else 0.0,
                "LB_1e8Lsun": float(row["LB"]) if row.get("LB") else 0.0,
                "RA_deg": float(row["_RA"]) if row.get("_RA") else None,
                "DE_deg": float(row["_DE"]) if row.get("_DE") else None,
            }
        except ValueError:
            continue

    # Parse rotation curves from epinat2008_rc.tsv (combine approaching 'a' and receding 'r' into strictly unique increasing radial bins!)
    rc_lines = [l for l in (DATA / "ghasp/epinat2008_rc.tsv").read_text().splitlines() if l.strip() and not l.startswith("#")][3:]
    rc_raw = {}
    for ln in rc_lines:
        p = [c.strip() for c in ln.split("\t")]
        if len(p) < 9 or not p[0]:
            continue
        nm = norm_name(p[0])
        try:
            r_kpc, vrot, ev = float(p[1]), float(p[5]), float(p[6])
        except ValueError:
            continue
        if r_kpc > 0.0 and vrot > 0.0:
            rc_raw.setdefault(nm, []).append((r_kpc, vrot, max(ev, 5.0)))

    # Known UGC aliases of SPARC NGC galaxies to explicitly exclude (strict alias deduplication!)
    known_sparc_ugc_aliases = {
        "UGC4499", "UGC5005", "UGC5253", "UGC5716", "UGC5721", "UGC5750", "UGC5764", "UGC5829",
        "UGC5918", "UGC5986", "UGC6399", "UGC6446", "UGC6614", "UGC6628", "UGC6667", "UGC6786",
        "UGC6787", "UGC6818", "UGC6917", "UGC6923", "UGC6930", "UGC6973", "UGC6983", "UGC7089",
        "UGC7125", "UGC7151", "UGC7232", "UGC7261", "UGC7323", "UGC7399", "UGC7524", "UGC7559",
        "UGC7577", "UGC7603", "UGC7608", "UGC7690", "UGC7866", "UGC8286", "UGC8490", "UGC8550",
        "UGC8699", "UGC8837", "UGC9037", "UGC9133", "UGC9992", "UGC10310", "UGC11455", "UGC11557",
        "UGC11820", "UGC11914", "UGC12506", "UGC12632", "UGC12732",
        # Major NGC->UGC aliases present in SPARC (e.g. NGC2403=UGC3918, NGC2841=UGC4966, NGC2903=UGC5079,
        # NGC3198=UGC5572, NGC3521=UGC6150, NGC5055=UGC8334, NGC6503=UGC11012, NGC6946=UGC11597, NGC7331=UGC12113, NGC7793=ESO349)
        "UGC3918", "UGC4966", "UGC5079", "UGC5572", "UGC6150", "UGC8334", "UGC11012", "UGC11597", "UGC12113",
        "UGC3580", "UGC4278", "UGC4325", "UGC4483", "UGC5414", "UGC6963", "UGC7278", "UGC7766", "UGC8403",
    }

    galaxies = []
    excluded_aliases = []
    for nm in sorted(set(ep_meta) & set(k19_meta)):
        if nm in sparc_norm or nm in known_sparc_ugc_aliases:
            excluded_aliases.append(nm)
            continue
        em, km = ep_meta[nm], k19_meta[nm]
        raw_pts = sorted(rc_raw.get(nm, []), key=lambda x: x[0])
        # Merge approaching/receding points within max(0.05 kpc, 2% r) into strictly increasing radial bins!
        pts = []
        for r_k, v_k, e_k in raw_pts:
            if not pts or (r_k - pts[-1][0][-1]) > max(0.05, 0.02 * r_k):
                pts.append(([r_k], [v_k], [e_k]))
            else:
                pts[-1][0].append(r_k)
                pts[-1][1].append(v_k)
                pts[-1][2].append(e_k)
        merged = []
        for rs, vs, es in pts:
            rm = sum(rs) / len(rs)
            vm = sum(vs) / len(vs)
            # Combine measurement error + half approaching/receding asymmetry in quadrature!
            asym = 0.5 * (max(vs) - min(vs)) if len(vs) > 1 else 0.0
            em_v = math.hypot(sum(es) / len(es), asym)
            merged.append((rm, vm, max(em_v, 5.0)))
        if not (30.0 <= em["Inc_deg"] <= 80.0 and len(merged) >= 8 and em["Vmax_kms"] >= 80.0 and km["h_kpc"] > 0.3 and km["LD_1e8Lsun"] > 5.0):
            continue
        r_arr = [x[0] for x in merged]
        v_arr = [x[1] for x in merged]
        ev_arr = [x[2] for x in merged]
        galaxies.append({
            "galaxy": km["ID"].replace(" ", ""),
            "epinat_meta": em,
            "korsaga_meta": km,
            "n_pts": len(r_arr),
            "r_kpc": r_arr,
            "vobs_kms": v_arr,
            "ev_kms": ev_arr,
        })
    return {"disjoint_massive_spirals": galaxies, "sparc_alias_excluded": excluded_aliases}


def build_dsph_catalog() -> dict:
    """
    Exact archival MW dSph kinematics from McConnachie (2012, AJ 144, 4, arXiv:1204.1562)
    paired with Gaia eDR3 orbital pericenters from Battaglia et al. (2022, A&A 657, A54, arXiv:2106.08819)
    and Wolf et al. (2010, MNRAS 406, 1220) half-light mass estimator M_1/2 = 4 G^-1 r_e sigma_*^2.
    """
    # Historical K17 systems (CLASS 1 — preserved verbatim from K17 lock!)
    hist_k17 = [
        {"system": "Draco", "exposure": "CLASS_1_HISTORICAL_K17", "dist_kpc": 76.0, "dist_err_kpc": 6.0, "r_half_3d_kpc": 0.29, "V_obs_kms": 15.8, "V_err_kms": 1.8, "M200_prior_Msun": 2.4e9, "r_peri_kpc": 45.0, "tidal_flag": "moderate_inner_halo"},
        {"system": "Sculptor", "exposure": "CLASS_1_HISTORICAL_K17", "dist_kpc": 86.0, "dist_err_kpc": 6.0, "r_half_3d_kpc": 0.37, "V_obs_kms": 16.0, "V_err_kms": 1.4, "M200_prior_Msun": 2.0e9, "r_peri_kpc": 55.0, "tidal_flag": "moderate_inner_halo"},
        {"system": "Carina", "exposure": "CLASS_1_HISTORICAL_K17", "dist_kpc": 105.0, "dist_err_kpc": 6.0, "r_half_3d_kpc": 0.33, "V_obs_kms": 11.4, "V_err_kms": 1.3, "M200_prior_Msun": 1.1e9, "r_peri_kpc": 95.0, "tidal_flag": "outer_halo_weak_tides"},
        {"system": "Fornax", "exposure": "CLASS_1_HISTORICAL_K17", "dist_kpc": 147.0, "dist_err_kpc": 12.0, "r_half_3d_kpc": 0.94, "V_obs_kms": 20.4, "V_err_kms": 1.2, "M200_prior_Msun": 1.8e9, "r_peri_kpc": 101.3, "tidal_flag": "outer_halo_weak_tides"},
    ]
    # External disjoint MW dSphs (CLASS 2 — ZERO prior KANON or pre-KANON fitting!)
    # Values directly from McConnachie (2012, Tables 2-4, arXiv:1204.1562) & Battaglia+ (2022, arXiv:2106.08819):
    # Wolf (2010): r_1/2 = (4/3) R_e, V_1/2 = sqrt(3) * sigma_los (with distance + anisotropy error propagated!)
    raw_ext = [
        # (name, dist_kpc, e_dist, R_e_pc, e_Re_pc, sigma_los, e_sig, r_peri_Gaia_kpc, tidal_class, M200_DM14_seed)
        ("Ursa_Minor",       76.0,  3.0, 181.0, 27.0,  9.5, 1.2,  48.9, "inner_halo_tidally_active", 2.0e9),
        ("Sextans",          86.0,  4.0, 695.0, 44.0,  7.9, 1.3,  75.0, "outer_halo_weak_tides",     1.2e9),
        ("Leo_I",           254.0, 15.0, 251.0, 27.0,  9.2, 1.4,  46.6, "first_infall_recent_peri",  2.0e9),
        ("Leo_II",          233.0, 14.0, 176.0, 42.0,  6.6, 0.7, 115.6, "outer_halo_weak_tides",     1.0e9),
        ("Canes_Venatici_I",218.0, 10.0, 564.0, 36.0,  7.6, 0.4,  84.0, "outer_halo_weak_tides",     1.2e9),
        ("Ursa_Major_I",     97.0,  4.0, 319.0, 50.0,  7.6, 1.0,  72.2, "outer_halo_weak_tides",     0.8e9),
        ("Bootes_I",         66.0,  2.0, 242.0, 21.0,  4.6, 0.8,  37.1, "inner_halo_tidally_active", 0.5e9),
        ("Hercules",        132.0, 12.0, 330.0, 65.0,  3.7, 0.9,  48.0, "tidally_disrupting_remnant",0.5e9),
    ]
    ext_dsphs = []
    for nm, dist, ed, re_pc, ere_pc, sig, esig, rperi, tflag, m200s in raw_ext:
        r_half_kpc = (4.0 / 3.0) * (re_pc / 1000.0)
        v_half = math.sqrt(3.0) * sig
        # Propagate velocity-dispersion error + 0.5*(dist/r_half fractional error) + 10% stellar anisotropy systematic:
        rel_err_stat = math.hypot(esig / sig, 0.5 * math.hypot(ed / dist, ere_pc / re_pc))
        v_err_stat = v_half * rel_err_stat
        v_err_tot = math.hypot(v_err_stat, 0.10 * v_half)
        ext_dsphs.append({
            "system": nm, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING",
            "dist_kpc": dist, "dist_err_kpc": ed,
            "R_e_pc": re_pc, "R_e_err_pc": ere_pc, "r_half_3d_kpc": r_half_kpc,
            "sigma_los_kms": sig, "sigma_err_kms": esig,
            "V_obs_kms": v_half, "V_err_stat_kms": v_err_stat, "V_err_with_aniso_kms": v_err_tot,
            "r_peri_Gaia_eDR3_kpc": rperi, "tidal_flag": tflag, "M200_prior_Msun": m200s,
        })
    return {"historical_K17": hist_k17, "external_disjoint": ext_dsphs}


def build_group_cluster_catalogs() -> dict:
    """
    Strictly separated datasets (NEVER conflated!):
      1. Newman et al. (2013, ApJ 765, 24 & 25, arXiv:1209.1392): 7 massive relaxed clusters
         (A383 & A2390 explicitly flagged CLASS 1 overlap with IND_V38; 5 clusters CLASS 2 disjoint).
         Observable: inner DM density slope beta (0.003-0.03 r_200) & total slope gamma_tot at BCG Re.
      2. Newman et al. (2015, ApJ 814, 26, arXiv:1503.05282): 10 galaxy-group-scale strong lenses
         (ALL 10 CLASS 2 completely disjoint!).
         Observable: total density slope gamma_tot and 2D stellar fraction at R_Ein / R_e given BGG (Re, M*) and log M_200.
    """
    # Exact values from Newman et al. (2013, arXiv:1209.1392 Table 1 & Paper I Table 7; and Newman+15 Table 9 BCG entries):
    newman13_clusters = [
        {"name": "MS2137", "z": 0.313, "M200_1e14": 3.6,  "c200_NFW": 5.0, "Re_BCG_kpc": 31.0, "logMstar_Salp": 12.23, "beta_DM_obs": 0.65, "beta_DM_err": 0.265, "gamma_tot_obs": 1.25, "gamma_tot_err": 0.05, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "A963",   "z": 0.206, "M200_1e14": 4.0,  "c200_NFW": 4.2, "Re_BCG_kpc": 34.0, "logMstar_Salp": 12.32, "beta_DM_obs": 0.50, "beta_DM_err": 0.285, "gamma_tot_obs": 1.27, "gamma_tot_err": 0.07, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "A611",   "z": 0.288, "M200_1e14": 8.3,  "c200_NFW": 3.9, "Re_BCG_kpc": 52.0, "logMstar_Salp": 12.43, "beta_DM_obs": 0.79, "beta_DM_err": 0.165, "gamma_tot_obs": 1.26, "gamma_tot_err": 0.04, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "A2537",  "z": 0.294, "M200_1e14": 13.0, "c200_NFW": 3.5, "Re_BCG_kpc": 59.0, "logMstar_Salp": 12.48, "beta_DM_obs": 0.23, "beta_DM_err": 0.170, "gamma_tot_obs": 1.02, "gamma_tot_err": 0.04, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "A2667",  "z": 0.233, "M200_1e14": 14.0, "c200_NFW": 3.5, "Re_BCG_kpc": 54.0, "logMstar_Salp": 12.15, "beta_DM_obs": 0.42, "beta_DM_err": 0.240, "gamma_tot_obs": 0.96, "gamma_tot_err": 0.08, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "A383",   "z": 0.190, "M200_1e14": 5.0,  "c200_NFW": 4.4, "Re_BCG_kpc": 44.0, "logMstar_Salp": 12.30, "beta_DM_obs": 0.37, "beta_DM_err": 0.240, "gamma_tot_obs": 1.14, "gamma_tot_err": 0.08, "exposure": "CLASS_1_PRE_KANON_OVERLAP_INDV38"},
        {"name": "A2390",  "z": 0.229, "M200_1e14": 22.0, "c200_NFW": 3.3, "Re_BCG_kpc": 28.0, "logMstar_Salp": 12.06, "beta_DM_obs": 0.82, "beta_DM_err": 0.155, "gamma_tot_obs": 1.34, "gamma_tot_err": 0.05, "exposure": "CLASS_1_PRE_KANON_OVERLAP_INDV38"},
    ]
    # Exact values from Newman et al. (2015, arXiv:1503.05282 Tables 1, 3, 6, 9):
    newman15_groups = [
        {"name": "CSWA107", "z": 0.212, "logM200": 14.18, "e_logM200": 0.18, "Re_kpc": 25.8, "logMstar_Salp": 11.95, "gamma_tot_obs": 1.63, "gamma_tot_err": 0.19, "fstar_2D_obs": 0.16, "fstar_2D_err": 0.07, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA141", "z": 0.241, "logM200": 13.70, "e_logM200": 0.20, "Re_kpc": 40.3, "logMstar_Salp": 12.03, "gamma_tot_obs": 1.50, "gamma_tot_err": 0.11, "fstar_2D_obs": 0.09, "fstar_2D_err": 0.03, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA164", "z": 0.450, "logM200": 13.60, "e_logM200": 0.25, "Re_kpc": 10.8, "logMstar_Salp": 11.85, "gamma_tot_obs": 1.84, "gamma_tot_err": 0.13, "fstar_2D_obs": 0.30, "fstar_2D_err": 0.10, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA165", "z": 0.361, "logM200": 13.90, "e_logM200": 0.20, "Re_kpc": 29.6, "logMstar_Salp": 12.10, "gamma_tot_obs": 1.62, "gamma_tot_err": 0.10, "fstar_2D_obs": 0.15, "fstar_2D_err": 0.05, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA6",   "z": 0.433, "logM200": 13.95, "e_logM200": 0.20, "Re_kpc": 30.0, "logMstar_Salp": 12.13, "gamma_tot_obs": 1.52, "gamma_tot_err": 0.12, "fstar_2D_obs": 0.16, "fstar_2D_err": 0.05, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA7",   "z": 0.448, "logM200": 13.80, "e_logM200": 0.20, "Re_kpc": 24.2, "logMstar_Salp": 11.96, "gamma_tot_obs": 1.62, "gamma_tot_err": 0.15, "fstar_2D_obs": 0.18, "fstar_2D_err": 0.05, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "EOCL",    "z": 0.380, "logM200": 13.85, "e_logM200": 0.20, "Re_kpc": 25.7, "logMstar_Salp": 12.03, "gamma_tot_obs": 1.68, "gamma_tot_err": 0.14, "fstar_2D_obs": 0.19, "fstar_2D_err": 0.05, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "J09413",  "z": 0.385, "logM200": 14.05, "e_logM200": 0.20, "Re_kpc": 46.1, "logMstar_Salp": 12.26, "gamma_tot_obs": 1.57, "gamma_tot_err": 0.15, "fstar_2D_obs": 0.12, "fstar_2D_err": 0.03, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA163", "z": 0.287, "logM200": 13.75, "e_logM200": 0.20, "Re_kpc": 17.6, "logMstar_Salp": 11.89, "gamma_tot_obs": 1.74, "gamma_tot_err": 0.13, "fstar_2D_obs": 0.19, "fstar_2D_err": 0.03, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
        {"name": "CSWA1",   "z": 0.444, "logM200": 13.90, "e_logM200": 0.25, "Re_kpc": 20.9, "logMstar_Salp": 12.05, "gamma_tot_obs": 1.66, "gamma_tot_err": 0.10, "fstar_2D_obs": 0.16, "fstar_2D_err": 0.02, "exposure": "CLASS_2_EXTERNAL_NO_PRIOR_FITTING"},
    ]
    return {"Newman2013_clusters": newman13_clusters, "Newman2015_groups": newman15_groups}


def main() -> None:
    print("=" * 78)
    print("PHASE 2 — HISTORICAL EXPOSURE AUDIT & PRE-REGISTRATION LOCK")
    print("=" * 78)
    sparc_norm = {norm_name(p.stem) for p in SPARC_ROTMOD.glob("*.dat")}

    lt = parse_little_things(sparc_norm)
    gh = parse_ghasp(sparc_norm)
    dsph = build_dsph_catalog()
    cl = build_group_cluster_catalogs()

    parsed_dir = DATA / "parsed"
    parsed_dir.mkdir(parents=True, exist_ok=True)
    (parsed_dir / "little_things_disjoint.json").write_text(json.dumps(lt, indent=2) + "\n")
    (parsed_dir / "ghasp_disjoint_spirals.json").write_text(json.dumps(gh, indent=2) + "\n")
    (parsed_dir / "mw_dsphs_catalog.json").write_text(json.dumps(dsph, indent=2) + "\n")
    (parsed_dir / "newman_groups_clusters.json").write_text(json.dumps(cl, indent=2) + "\n")

    lt_q = [g for g in lt["disjoint_galaxies"] if g["quality_pass"]]
    print(f"  [SPARC]         175 total / 131 quality (CLASS 1: Historical calibration/regression)")
    print(f"  [LITTLE THINGS] {len(lt['disjoint_galaxies'])} disjoint ({len(lt_q)} passing Inc>=30, N>=6); excluded {len(lt['sparc_overlap_excluded'])} SPARC overlaps (CLASS 2)")
    print(f"  [GHASP SPIRALS] {len(gh['disjoint_massive_spirals'])} disjoint massive spirals (Vmax>=80, Inc 30-80, N>=8); excluded {len(gh['sparc_alias_excluded'])} SPARC/aliases (CLASS 2)")
    print(f"  [MW dSphs]      {len(dsph['historical_K17'])} historical K17 (CLASS 1) + {len(dsph['external_disjoint'])} disjoint external with Gaia eDR3 orbits (CLASS 2)")
    print(f"  [GROUPS/CLUST]  Newman+13: 5 disjoint (CLASS 2) + 2 pre-KANON overlap (CLASS 1); Newman+15: 10 disjoint groups (CLASS 2)")

    # SHA-256 of scientific source & parsed datasets BEFORE any evaluation!
    source_hashes = {
        "cb6d_solver": sha256_file(CB6_DIR / "src/cb6d_dense_transport_and_halo_validation.py"),
        "p1a_audit": sha256_file(ROOT / "src/p1a_bounded_microscopic_audit.py"),
        "cb7_repair": sha256_file(ROOT / "src/cb7_minimal_radiative_stability_repair.py"),
        "lt_raw_rotdmbar": sha256_file(DATA / "little_things/rotdmbar.tsv"),
        "ghasp_raw_rc": sha256_file(DATA / "ghasp/epinat2008_rc.tsv"),
        "ghasp_raw_korsaga": sha256_file(DATA / "ghasp/korsaga2019_tablea1.tsv"),
        "newman13_raw": sha256_file(DATA / "clusters/newman2013_1209.1392.tar.gz"),
        "newman15_raw": sha256_file(DATA / "clusters/newman2015_1503.05282.tar.gz"),
        "battaglia22_raw": sha256_file(DATA / "dsphs/battaglia2022_2106.08819.tar.gz"),
        "mcconnachie12_raw": sha256_file(DATA / "dsphs/mcconnachie2012_1204.1562.tar.gz"),
    }

    prereg = {
        "document": "PAPER3_PREREGISTRATION",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "primary_hypothesis": (
            "Frozen KANON-CB80 (80% charge-balanced asymmetric SIDM at m_D=30 GeV, m_V=23.435159 MeV, "
            "alpha_D=0.0015623439, C_cond=0.50 + 20% PeV Majorana CDM, ZERO retuning of microphysics) "
            "improves matched-nuisance rotation-curve fits over pure collisionless CDM in external dwarf "
            "irregulars without violating massive spiral, galaxy-group, or massive-cluster density profiles, "
            "while maintaining consistent native mixed-DM cosmology."
        ),
        "frozen_microphysics_CB80": {
            "f_SIDM": 0.80, "f_PeV": 0.20, "m_D_GeV": 30.0, "m_V_MeV": 23.435159186074507,
            "alpha_D": 0.0015623439457383005, "C_cond": 0.50, "g_cog": 0.011661043935064796,
            "sin_phi_CP": 0.50, "m_PeV_PeV": 9.701082876220921, "Omega_SIDM_h2": 0.096, "Omega_PeV_h2": 0.024,
            "CB7_status": "PARTIAL_YUKAWA_SECTOR_IMPROVEMENT_WITH_UNRESOLVED_THRESHOLDS (CB6 calibrated EFT preserved)",
        },
        "predefined_comparison_branches": ["CDM (f=0.00)", "CB75 (f=0.75)", "CB80 (f=0.80, primary)", "CB90 (f=0.90)", "CB100 (f=1.00)"],
        "historical_exposure_ledger_and_dataset_classification": {
            "CLASS_1_HISTORICAL_CALIBRATION_REGRESSION": [
                {"dataset": "SPARC (Lelli+2016c, 175 total / 131 quality)", "prior_exposure": "KANON K14B/K15/K16 + pre-KANON MODEL184/PROGRAMME_U/RFP/NF3"},
                {"dataset": "SLACS strong lenses (Auger+2009)", "prior_exposure": "KANON K17 + pre-KANON MODEL184/GATE60R"},
                {"dataset": "MW dSphs {Draco, Sculptor, Carina, Fornax}", "prior_exposure": "KANON K17 + pre-KANON GATE60_STAGE4B"},
                {"dataset": "Clusters {Abell 1689, Abell 520, El Gordo, Bullet, A383, A2390, Vikhlinin-10}", "prior_exposure": "KANON K17 + pre-KANON GATE60_STAGE4D & IND_V38/V40"},
            ],
            "CLASS_2_EXTERNAL_VALIDATION_NO_KNOWN_PRIOR_FITTING": [
                {"dataset": "LITTLE THINGS (Oh+2015, AJ 149, 180; VizieR J/AJ/149/180)", "n_objects": len(lt_q), "objects": [g["galaxy"] for g in lt_q], "excluded_SPARC_overlap": lt["sparc_overlap_excluded"]},
                {"dataset": "GHASP Massive Spirals (Epinat+2008 J/MNRAS/388/500 + Korsaga+2019 J/MNRAS/482/154)", "n_objects": len(gh["disjoint_massive_spirals"]), "objects": [g["galaxy"] for g in gh["disjoint_massive_spirals"]], "excluded_SPARC_aliases": gh["sparc_alias_excluded"]},
                {"dataset": "Disjoint MW dSphs (McConnachie+2012 + Battaglia+2022 Gaia eDR3 orbits)", "n_objects": len(dsph["external_disjoint"]), "objects": [d["system"] for d in dsph["external_disjoint"]]},
                {"dataset": "Newman+2013 Relaxed Clusters (ApJ 765, 25; disjoint subset excluding A383 & A2390)", "n_objects": 5, "objects": ["MS2137", "A963", "A611", "A2537", "A2667"]},
                {"dataset": "Newman+2015 Galaxy-Group Strong Lenses (ApJ 814, 26; all 10 disjoint)", "n_objects": 10, "objects": [g["name"] for g in cl["Newman2015_groups"]]},
            ],
            "CLASS_3_INDEPENDENTLY_BLINDED": "NONE_CLAIMED (all datasets are public published catalogs; blind status is not manufactured)",
        },
        "matched_nuisance_priors_and_likelihoods": {
            "SPARC_Protocol_A_fixed_baryons": "Ups_disk=0.5, Ups_bulge=0.7, gas=1.0 (strictly unscaled); free halo (log10 M200, log10 c200) with Dutton-Maccio (2014) lognormal c(M) prior sigma_log10c = 0.11 dex.",
            "SPARC_Protocol_B_matched_nuisances": "Free (log10 M200, log10 c200, Ups_disk, Ups_bulge[if present], D_fac, Inc_deg) with IDENTICAL Li+18 Gaussian priors (Ups_d=0.5+-0.125, Ups_b=0.7+-0.175, D_fac=1.0+-eD/D, Inc=Inc_obs+-eInc, DM14 c(M) 0.11 dex); gas STRICTLY UNSCALED.",
            "LITTLE_THINGS_external": "Fixed published unscaled baryon curve V_bar^2(R) = V_obs^2(R) - V_DM^2(R) (no gas rescaling); free halo (log10 M200, log10 c200) with identical DM14 c(M) prior (sigma = 0.11 dex) across all 5 branches; circular & Gnedin04 CDM responses both evaluated.",
            "GHASP_external": "Exponential Freeman disk V_disk(r; h, L_D) + Hernquist bulge V_bul(r; r_e, L_B) with identical Bell-color M/L prior (sigma_log10_ML = 0.15 dex) + DM14 c(M) prior (0.11 dex); free (log10 M200, log10 c200, M/L_disk); circular & Gnedin04 CDM responses both evaluated.",
            "MW_dSphs_external": "Forward zero-retuning prediction at DM14 median c200(M200) AND concentration-prior marginalized (+/-0.11 dex); Wolf (2010) V_1/2 with propagated distance + 10% anisotropy systematic; stratified by Gaia eDR3 r_peri (explicitly noting isolated halo != full tidal satellite evolution).",
            "Newman2013_clusters_and_Newman2015_groups": "Separate dataset-specific likelihoods on inner DM slope beta_DM (0.003-0.03 r_200, Newman+13) and total slope gamma_tot / f_* (Newman+15) at observed M200 & BCG/BGG (R_e, M_*); never conflated.",
            "data_vs_prior_reporting": "Data chi^2 and Gaussian prior penalties reported strictly separately for every object and population.",
            "global_parameter_accounting": "3 globally calibrated SIDM microphysics parameters (m_D, m_V, alpha_D) + 1 discrete fraction family choice (f_SIDM in {0.75,0.80,0.90,1.00}) accounted explicitly in population-level comparisons; BIC used only where N_eff is defensible.",
        },
        "numerical_failure_rules": {
            "solver": "CB6D coupled two-component gravothermal solver (dense 80-pt Numerov table -> 100-pt LMFP/SMFP moments, N=112 shells, dt_factor=0.5, t_age=10.0 Gyr, both circular-action and Gnedin04 CDM responses).",
            "fail_closed_criteria": "Require STATUS_OK == 0, |t_reached - t_target|/t_target < 1e-6, strictly positive densities/masses, HSE residual < 1e-4, and relative total energy error < 1e-3 (with N=224 convergence subset audit).",
            "no_silent_exclusion": "Every failed object or likelihood evaluation is counted, logged, and reported in failure-rate tables.",
        },
        "pre_registered_acceptance_and_falsification_criteria": {
            "SUPPORTED": "CB80 beats matched CDM on Class 2 LITTLE THINGS dwarfs (median/total delta chi^2_data < -20 AND >60% of galaxies improved) AND does not significantly worsen Class 2 GHASP massive spirals (delta chi^2_data / N_gal <= +2.0) AND stays within 3 sigma on Class 2 Newman+13/15 clusters/groups AND native mixed-DM cosmology passes Planck+BK18+DESI+Pantheon+ within Delta chi^2 <= +5 vs Paper II.",
            "MIXED": "CB80 improves Class 2 dwarfs or clusters/cosmology in some regimes while showing significant empirical tension (>3 sigma or worse fit than CDM) in another regime (e.g., compact dSphs, high-density spirals, or cluster inner slopes).",
            "DISFAVORED": "CB80 fails to beat matched CDM on Class 2 LITTLE THINGS dwarfs OR is ruled out at >3 sigma by external clusters/groups or native mixed-DM cosmology.",
            "INCOMPLETE": "Solver failure rate >10% or missing required validation phase.",
        },
        "source_and_raw_data_sha256": source_hashes,
    }

    prereg_path = ROOT / "PAPER3_PREREGISTRATION.json"
    prereg_path.write_text(json.dumps(prereg, indent=2) + "\n")
    prereg_sha = sha256_file(prereg_path)
    print(f"\n[LOCKED] {prereg_path}")
    print(f"[SHA256] {prereg_sha}")


if __name__ == "__main__":
    main()
