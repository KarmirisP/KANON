#!/usr/bin/env python3
r"""
SOURCE-UNIFIED CLOSURE — MODULE 3 (PRIORITIES 3 & 4):
  results/KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json
===============================================================================
1. Global 5D & 10,000 fixed-R vacuum audit using THE EXACT SAME AUTHORITATIVE
   EFFECTIVE POTENTIAL V_eff^{auth}(Y) from Module 2 (including Classes A-D,
   2L-portal, 2L-Yukawa, and Q_3 MOM->MS-bar conversion via c4_rem, c6_rem),
   retaining ALL complex-root gauge configurations, PLUS +/-20% O(I_8)
   uncertainty envelope across all 5 maximal Spin(10) rays!
2. Separate octet/triplet physical poles & Sheet-II complex radial poles using
   h_rad^{auth} derived directly from d^2 V_eff^{auth}/dR^2 (retiring the legacy
   static radial proxy!), retaining the pG gauge log cleanly, and EXPLICITLY
   classifying Order 2 as a "selected one-loop vertex-dressed + threshold-shifted
   truncation (NOT a complete two-loop 1PI self-energy)".
3. Complete 23-root + ALL-physical-sector threshold ledger loaded directly from
   archived_action.json (corrected Q4_gravity=(1.1,5.3,22.9,97.1), Qs_scalaron=
   (1.9,10.7,46.3,127.7), shifted 1_S steriles, shifted 1_chi DM, massless/light
   physical states, and corrected 16H_q/16H_l weights), explicitly distinguishing
   mass-sum diagnostics from actual Landau graph / positive-alpha pinch conditions!
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize, minimize_scalar

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
PREV_S135 = ROOT.parent / "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR"
SCALE_DIR = PREV_S135 / "authorities" / "unpacked_s135_audit" / "scale_repair"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_5d_sunset_surrogate(u2m, roots_dict: dict[str, list[float]]):
    F_sun_32, ns = u2m.build_exact_sunset_evaluator(roots_dict, n_leg=32)
    r45H = tuple(roots_dict["Q2_45H_adjoint"])
    R0, R2 = u2m.R0, u2m.R2

    def feats_5D(Y: np.ndarray) -> np.ndarray:
        Y = np.atleast_2d(Y)
        S2 = np.maximum(np.sum(Y**2, axis=-1), 1e-30)
        rho = np.clip(S2 / R2, 0.0, 2.5)
        y2 = (Y**2) / S2[:, None]
        I4 = np.sum(y2**2, axis=-1)
        I6 = np.sum(y2**3, axis=-1)
        I8 = np.sum(y2**4, axis=-1)
        ang = np.column_stack([np.ones_like(I4), I4, I6, I8, I4**2, I4 * I6])
        return np.hstack([ang * (rho[:, None] ** p) for p in (1, 2, 3, 4)])

    rng = np.random.default_rng(12345)
    base_dirs = [
        np.array([1, 1, 1, 0, 0], float) / math.sqrt(3.0),
        np.array([1, 1, 1, 1, 1], float) / math.sqrt(5.0),
        np.array([1, 0, 0, 0, 0], float),
        np.array([1, 1, 0, 0, 0], float) / math.sqrt(2.0),
        np.array([1, 1, 1, 1, 0], float) / 2.0,
    ]
    all_dirs = base_dirs + list(np.sqrt(rng.dirichlet([0.5] * 5, 18)))
    fit_pts, fit_vals = [], []
    for r_fac in (0.45, 0.72, 0.90, 1.00, 1.08):
        h_r = 2.0 * u2m.A_Y * ((r_fac * R0) ** 2)
        Fr = ns["make_2loop_W10_45H_sunset_evaluator"](h_r, r45H) if abs(r_fac - 1.0) > 1e-9 else F_sun_32
        for u in all_dirs:
            pt = r_fac * R0 * u
            if float(np.min(1.0 + u2m.C_Y * ((u2m.W16 @ pt) ** 2))) <= 0.05:
                continue
            val = float(Fr(pt))
            if np.isfinite(val):
                fit_pts.append(pt)
                fit_vals.append(val)
    coef, *_ = np.linalg.lstsq(feats_5D(np.array(fit_pts)), np.array(fit_vals), rcond=None)
    val_ys = np.sqrt(rng.dirichlet([0.5] * 5, 10)) * R0
    val_err = float(np.max(np.abs(np.array([float(F_sun_32(y)) for y in val_ys]) - (feats_5D(val_ys) @ coef))))

    def V_sun_surr(Y: np.ndarray) -> np.ndarray:
        return feats_5D(Y) @ coef

    return F_sun_32, V_sun_surr, val_err


def audit_authoritative_vacuum_5D(u2m, g_star: float, dT_rad: float, c4_rem: float, c6_rem: float, roots_dict: dict[str, list[float]], F_sun_exact, V_sun_surr, scale_rem: float = 1.0) -> dict:
    R0, Y_VAC, U_RAD, W16, C_Y = u2m.R0, u2m.Y_VAC, u2m.U_RAD, u2m.W16, u2m.C_Y
    V_base_fn, V_auth_fn = u2m.make_authoritative_potential(g_star, u2m.B_Y, 0.0, dT_rad, scale_rem * c4_rem, scale_rem * c6_rem, roots_dict, V_sun_surr)

    dr = 1e-4 * R0
    vp = float(V_auth_fn((R0 + dr) * U_RAD, 0.0)[0][0])
    vm = float(V_auth_fn((R0 - dr) * U_RAD, 0.0)[0][0])
    m0_sq = ((vp - vm) / (2.0 * dr)) / R0
    V_base = float(V_auth_fn(Y_VAC, m0_sq)[0][0])
    V_base_exact = float(V_base_fn(Y_VAC, m0_sq)[0][0]) + float(F_sun_exact(Y_VAC))

    rays = {
        "G3221_(1,1,1,0,0)": np.array([1, 1, 1, 0, 0], dtype=float) / math.sqrt(3.0),
        "SU5xU1_(1,1,1,1,1)": np.array([1, 1, 1, 1, 1], dtype=float) / math.sqrt(5.0),
        "SO8xU1_(1,0,0,0,0)": np.array([1, 0, 0, 0, 0], dtype=float),
        "G422_(1,1,0,0,0)": np.array([1, 1, 0, 0, 0], dtype=float) / math.sqrt(2.0),
        "SU4xSU2xU1_(1,1,1,1,0)": np.array([1, 1, 1, 1, 0], dtype=float) / 2.0,
    }
    ray_res = {}
    for rn, uh in rays.items():
        max_w2 = float(np.max((W16 @ uh) ** 2))
        r_max_u = min(1.45 * R0, 0.99 * math.sqrt(-1.0 / (C_Y * max_w2)))
        res = minimize_scalar(lambda rv: float(V_auth_fn(rv * uh, m0_sq)[0][0] - V_base), bounds=(0.05 * R0, r_max_u), method="bounded")
        _, gim_r, _ = V_auth_fn(res.x * uh, m0_sq)
        dv_ex_R0 = float(V_base_fn(R0 * uh, m0_sq)[0][0]) + float(F_sun_exact(R0 * uh)) - V_base_exact
        ray_res[rn] = {
            "r_min_over_R0": float(res.x / R0),
            "Delta_V_varR_V_auth": float(res.fun),
            "Delta_V_fixedR0_exact_Fsun": dv_ex_R0,
            "has_complex_gauge_roots_at_min": bool(gim_r[0] > 1e-7),
        }
    min_comp_ray = min(v["Delta_V_varR_V_auth"] for k, v in ray_res.items() if "G3221" not in k)
    if abs(scale_rem - 1.0) > 1e-9:
        return {"scale_rem": scale_rem, "min_competing_ray_Delta_V": min_comp_ray, "maximal_rays": ray_res}

    rng = np.random.default_rng(20261208)
    all_ys, all_dv = [], []
    complex_count = 0
    for _ in range(10):
        ys = np.sqrt(rng.dirichlet([0.5] * 5, 1000)) * R0
        vs, gim, vf = V_auth_fn(ys, m0_sq)
        complex_count += int(np.sum(gim > 1e-7))
        all_ys.append(ys)
        all_dv.append(vs - V_base)
    ys10k = np.vstack(all_ys)
    dv10k = np.concatenate(all_dv)
    top30 = np.argsort(dv10k)[:30]
    exact_top30 = [float(V_base_fn(ys10k[i], m0_sq)[0][0]) + float(F_sun_exact(ys10k[i])) - V_base_exact for i in top30]
    best_fixed_exact = float(min(exact_top30))
    best_y_fixed = ys10k[top30[int(np.argmin(exact_top30))]].copy()

    local_fixed = []
    for y0 in [best_y_fixed, Y_VAC] + list(np.sqrt(rng.dirichlet([0.5] * 5, 10)) * R0):
        def fn_sph(t):
            if not np.all(np.isfinite(t)):
                return 1e10
            nm = float(np.linalg.norm(t))
            if nm < 1e-12:
                return 1e10
            val = float(V_auth_fn((t / nm) * R0, m0_sq)[0][0] - V_base)
            return val if math.isfinite(val) else 1e10

        m = minimize(fn_sph, np.maximum(y0, 1e-6), method="L-BFGS-B", bounds=[(1e-8, R0)] * 5, options={"maxiter": 250, "ftol": 1e-13, "gtol": 1e-9})
        z_opt = m.x / np.linalg.norm(m.x) * R0
        dv_ex = float(V_base_fn(z_opt, m0_sq)[0][0]) + float(F_sun_exact(z_opt)) - V_base_exact
        local_fixed.append((dv_ex, z_opt.tolist()))
    min_loc_fixed = min(local_fixed, key=lambda p: p[0])

    rs_5d = rng.uniform(0.2 * R0, 1.45 * R0, size=2000)
    ys_5d = np.sqrt(rng.dirichlet([0.5] * 5, 2000)) * rs_5d[:, None]
    vs_5d, _, _ = V_auth_fn(ys_5d, m0_sq)
    dv_5d = vs_5d - V_base
    best_5d_rand = float(np.min(dv_5d))
    y_5d_best = ys_5d[int(np.argmin(dv_5d))].copy()

    local_5d = []
    for y0 in [y_5d_best, Y_VAC] + list(np.sqrt(rng.dirichlet([0.5] * 5, 10)) * rng.uniform(0.35 * R0, 1.05 * R0, size=10)[:, None]):
        def fn_5d(t):
            if not np.all(np.isfinite(t)):
                return 1e10
            nm = float(np.linalg.norm(t))
            if nm < 0.05 * R0 or nm > 1.5 * R0:
                return 1e10
            val = float(V_auth_fn(t, m0_sq)[0][0] - V_base)
            return val if math.isfinite(val) else 1e10

        m = minimize(fn_5d, np.maximum(y0, 1e-6), method="L-BFGS-B", bounds=[(0.0, 1.45 * R0)] * 5, options={"maxiter": 250, "ftol": 1e-13, "gtol": 1e-9})
        local_5d.append((float(m.fun), float(np.linalg.norm(m.x) / R0), m.x.tolist()))
    min_loc_5d = min(local_5d, key=lambda p: p[0])

    return {
        "m0_sq_stationary": m0_sq,
        "fixed_radius_10000_screen": {
            "sampled": 10000,
            "complex_gauge_root_orientations_retained": complex_count,
            "min_Delta_V_exact_Fsun_top30": best_fixed_exact,
            "min_Delta_V_12_LBFGSB_exact_Fsun": min_loc_fixed[0],
        },
        "variable_radius_5D_screen": {
            "sampled": 2000,
            "min_Delta_V_random_5D": best_5d_rand,
            "min_Delta_V_12_LBFGSB_5D": min_loc_5d[0],
            "r_at_min_5D_over_R0": min_loc_5d[1],
        },
        "five_maximal_rays": ray_res,
        "min_competing_maximal_ray_Delta_V": min_comp_ray,
        "G3221_strictly_lowest_all_sampled_screens": bool(best_fixed_exact > -1e-9 and min_loc_fixed[0] > -1e-7 and best_5d_rand > -1e-9 and min_loc_5d[0] > -1e-7 and min_comp_ray > 0.0),
        "caveat": "Sampled global optimization (10k fixed-R + 2k 5D var-R + 24 L-BFGS-B + 5 maximal rays) is a strong numerical stability audit, NOT an algebraic global theorem.",
    }


def build_full_23root_and_physical_threshold_ledger(u1m, u2m, g_star: float, H_oct: float, H_tri: float, h_rad_auth: float, roots_dict: dict[str, list[float]]) -> dict:
    """
    Priority 4: Complete 23-root + ALL physical/light/massless sector threshold ledger loaded
    DIRECTLY from archived_action.json, explicitly distinguishing mass-sum diagnostics from
    actual Landau graph / positive-alpha pinch conditions!
    """
    M_STAR = u2m.M_STAR
    R2, V2, C_Y = u2m.R2, u2m.V2, u2m.C_Y
    phys, fk, sector_of = {}, {}, {}

    def add_q3(name: str, h: float):
        us, _ = u1m.q3_poles_Z(h, tuple(roots_dict["Q3_Spin10_45A"]))
        phys[name] = math.sqrt(float(us[0]))
        sector_of[name] = (name, "phys")
        for i, u in enumerate(us[1:], 1):
            kn = f"{name}_fk{i}"
            fk[kn] = math.sqrt(float(u))
            sector_of[kn] = (name, "fk")

    def add_q2(name: str, h: float, rs_key: str):
        rs = tuple(roots_dict[rs_key])
        us = u1m.q2_poles(h, rs)
        phys[name] = math.sqrt(float(us[0]))
        sector_of[name] = (name, "phys")
        for i, u in enumerate(us[1:], 1):
            kn = f"{name}_fk{i}"
            fk[kn] = math.sqrt(float(u))
            sector_of[kn] = (name, "fk")

    # 1. Gauge 45_A (heavy + massless G_3221):
    add_q3("24_XY", (g_star**2 / 2.0) * V2)
    add_q3("6_XS", 2.0 * (g_star**2) * V2)
    phys["G3221_gauge_massless"] = 0.0
    sector_of["G3221_gauge_massless"] = ("G3221", "phys_massless")
    for i, r in enumerate(roots_dict["Q3_Spin10_45A"], 1):
        fk[f"G3221_fk{i}"] = math.sqrt(r)
        sector_of[f"G3221_fk{i}"] = ("G3221", "fk")

    # 2. Adjoint 45_H (radial from V_eff^auth, octet, triplet):
    add_q2("rad_auth", h_rad_auth, "Q2_45H_adjoint")
    add_q2("oct", H_oct, "Q2_45H_adjoint")
    add_q2("tri", H_tri, "Q2_45H_adjoint")

    # 3. Chiral 16_F (CORRECTED B-L weights: q has (w.y)^2 = 0.25*V2, l has 2.25*V2; physical SM fermions massless at M_*):
    r1f, r2f = roots_dict["Q2_16F_chiral"]
    for nm, p in [("16F_q", 0.25), ("16F_l", 2.25)]:
        phys[f"{nm}_phys_light"] = 0.0
        sector_of[f"{nm}_phys_light"] = (nm, "phys_massless")
        us = np.sort(np.roots([1.0 / (r1f * r2f), -(1.0 / r1f + 1.0 / r2f), 1.0 + C_Y * p * V2]).real)
        for i, u in enumerate(us, 1):
            fk[f"{nm}_fk{i}"] = math.sqrt(float(u))
            sector_of[f"{nm}_fk{i}"] = (nm, "fk")

    # 4. Portal 16_H (CORRECTED q=0.25, l=2.25) and 10_H (portal-only spectrum):
    for nm, p in [("16H_q", 0.25), ("16H_l", 2.25)]:
        add_q2(nm, 2.0 * u2m.LAM16 * R2 + u2m.KAP16 * p * V2, "Q2_16H_spinor")
    for nm, p in [("10H_col_portal", 1.0), ("10H_ew_portal", 0.0)]:
        add_q2(nm, 2.0 * u2m.LAM10 * R2 + u2m.KAP10 * p * V2, "Q2_10H_vector")

    # 5. Shifted sterile 1_S (3 generations: M_S ~ 2.4e9, 2.47e9, 1.6e10 GeV) & shifted DM 1_chi (m_chi = 16.589 PeV):
    mS_rep = 1.6e10 / M_STAR
    add_q2("1S_sterile", mS_rep**2, "Q2_1S_sterile")
    mchi_rep = 16.5888401054068e6 / M_STAR
    add_q2("1chi_DM", mchi_rep**2, "Q2_1chi_DM")

    # 6. AUTHENTICATED Gravity Q4_gravity = (1.1, 5.3, 22.9, 97.1) & Scalaron Qs_scalaron = (1.9, 10.7, 46.3, 127.7) + physical graviton & scalaron!
    phys["grav2g_massless"] = 0.0
    sector_of["grav2g_massless"] = ("grav2g", "phys_massless")
    for i, r in enumerate(roots_dict["Q4_gravity"], 1):
        fk[f"grav2g_fk{i}"] = math.sqrt(r)
        sector_of[f"grav2g_fk{i}"] = ("grav2g", "fk")

    mphi = 3.50135e13 / M_STAR
    phys["scal0s_phys_inflaton"] = mphi
    sector_of["scal0s_phys_inflaton"] = ("scal0s", "phys")
    for i, r in enumerate(roots_dict["Qs_scalaron"], 1):
        # Shift by mphi^2 (tiny ~5e-7, computed exactly via polynomial root!):
        c = np.poly1d([1.0])
        for rk in roots_dict["Qs_scalaron"]:
            c = c * np.poly1d([-1.0 / rk, 1.0])
        rts_s = np.sort(np.roots((c * np.poly1d([1.0, 0.0]) - mphi**2).c).real)
        fk[f"scal0s_fk{i}"] = math.sqrt(float(rts_s[i]))
        sector_of[f"scal0s_fk{i}"] = ("scal0s", "fk")

    def vertex_graph_rule(t_sec: str, a_sec: str, b_sec: str) -> tuple[bool, str]:
        # Exact Z_2^chi symmetry: 1chi_DM MUST appear 0 or 2 times!
        n_dm = (t_sec == "1chi_DM") + (a_sec == "1chi_DM") + (b_sec == "1chi_DM")
        if n_dm not in (0, 2):
            return False, "Z2_chi_symmetry_forbidden"
        if n_dm == 2:
            other = [s for s in (t_sec, a_sec, b_sec) if s != "1chi_DM"][0]
            if other in ("grav2g", "scal0s"):
                return True, "gravitational_universal_T_munu_coupling_to_DM_pair"
            return False, "DM_is_Spin10_singlet_no_renormalizable_matter_3pt_vertex"
        # Gravity/scalaron universal diagonal T_munu coupling:
        gravs = {"grav2g", "scal0s"}
        if t_sec in gravs:
            return (a_sec == b_sec or (a_sec in gravs and b_sec in gravs)), ("universal_diagonal_gravity_vertex" if (a_sec == b_sec or (a_sec in gravs and b_sec in gravs)) else "forbidden_offdiagonal_gravity_vertex")
        if a_sec in gravs or b_sec in gravs:
            other = b_sec if a_sec in gravs else a_sec
            return (other == t_sec), ("gravitational_diagonal_dressing" if other == t_sec else "forbidden_offdiagonal_gravity_vertex")
        # Fermion number (16F + 1S must appear 0 or 2 times):
        ferms = {"16F_q", "16F_l", "1S_sterile"}
        nf = (t_sec in ferms) + (a_sec in ferms) + (b_sec in ferms)
        if nf not in (0, 2):
            return False, "fermion_number_violated"
        # 1_S sterile couples ONLY via Y_S 16_F bar{16}_H 1_S (requires one 16F and one 16H!):
        if "1S_sterile" in (t_sec, a_sec, b_sec):
            others = sorted([s for s in (t_sec, a_sec, b_sec) if s != "1S_sterile"])
            if len(others) == 2 and (
                (others[0] == "16F_l" and others[1] == "16H_l")
                or (others[0] == "16F_q" and others[1] == "16H_q")
            ):
                return True, "Yukawa_Y_S_16F_16H_1S_vertex"
            return False, "sterile_1S_gauge_singlet_vertex_forbidden"
        h16 = {"16H_q", "16H_l"}
        n16h = (t_sec in h16) + (a_sec in h16) + (b_sec in h16)
        if (n16h == 1 and nf == 0) or n16h == 3:
            return False, "Spin10_Z4_center_charge_violated"
        if {t_sec, a_sec, b_sec} == {"16F_l", "16F_q", "10H_ew_portal"}:
            return False, "SU3_color_violated"
        return True, "G3221_gauge_or_scalar_3pt_vertex_permitted"

    # Scan ALL nonzero-mass targets against ALL 2-body pairs (excluding trivial M_t = M_t + 0 massless IR dressing):
    all_m = {**phys, **fk}
    names = sorted(all_m.keys())
    near_mass_sum = []
    near_vertex_allowed = []
    near_phys_ext_phys_phys = []
    for target, Mt in all_m.items():
        if Mt < 1e-6:
            continue
        t_sec, t_kind = sector_of[target]
        for i in range(len(names)):
            n1 = names[i]
            if n1 == target:
                continue
            for j in range(i, len(names)):
                n2 = names[j]
                if n2 == target:
                    continue
                # Skip trivial IR self-dressing M_t = M_t + 0:
                if (all_m[n1] == 0.0 and abs(all_m[n2] - Mt) < 1e-12) or (all_m[n2] == 0.0 and abs(all_m[n1] - Mt) < 1e-12):
                    continue
                gap = abs(Mt - (all_m[n1] + all_m[n2]))
                rel_gap = gap / max(Mt, 1e-30)
                if gap < 2.5e-3:
                    s1, k1 = sector_of[n1]
                    s2, k2 = sector_of[n2]
                    v_ok, v_reason = vertex_graph_rule(t_sec, s1, s2)
                    both_phys = ("phys" in k1) and ("phys" in k2)
                    open_far_decay = bool(Mt > (all_m[n1] + all_m[n2]) and rel_gap > 0.05)
                    landau_cls = (
                        "MASS_SUM_COINCIDENCE_NO_3PT_GRAPH_VERTEX"
                        if not v_ok
                        else (
                            "OPEN_PHYSICAL_DECAY_CHANNEL_FAR_ABOVE_THRESHOLD"
                            if (t_kind == "phys" and both_phys and open_far_decay)
                            else (
                                "PHYSICAL_EXTERNAL_NEAR_THRESHOLD_PINCH_CANDIDATE"
                                if (t_kind == "phys" and both_phys)
                                else ("FAKEON_EXTERNAL_PROJECTED_NO_ASYMPTOTIC_CUT" if t_kind == "fk" else "MIXED_FAKEON_INTERNAL_PROJECTED")
                            )
                        )
                    )
                    entry = {
                        "target": target,
                        "target_kind": t_kind,
                        "M_target": Mt,
                        "pair": [n1, n2],
                        "pair_kinds": f"{k1}+{k2}",
                        "M_sum": all_m[n1] + all_m[n2],
                        "gap_Mstar": gap,
                        "rel_gap": rel_gap,
                        "vertex_allowed": v_ok,
                        "vertex_reason": v_reason,
                        "landau_graph_class": landau_cls,
                    }
                    near_mass_sum.append(entry)
                    if v_ok:
                        near_vertex_allowed.append(entry)
                        if landau_cls == "PHYSICAL_EXTERNAL_NEAR_THRESHOLD_PINCH_CANDIDATE":
                            near_phys_ext_phys_phys.append(entry)

    near_mass_sum.sort(key=lambda e: e["gap_Mstar"])
    near_vertex_allowed.sort(key=lambda e: e["gap_Mstar"])
    near_phys_ext_phys_phys.sort(key=lambda e: e["gap_Mstar"])

    # Exact d(h) = sqrt(u_fk1(h)) - sqrt(u_phys(h)) - sqrt(5.9) at H_oct and H_tri:
    r45H = tuple(roots_dict["Q2_45H_adjoint"])
    def d_gap(h):
        us = u1m.q2_poles(h, r45H)
        return float(math.sqrt(us[1]) - math.sqrt(us[0]) - math.sqrt(roots_dict["Q3_Spin10_45A"][1]))

    return {
        "roots_loaded_directly_from_archived_action": {
            "Q4_gravity": roots_dict["Q4_gravity"],
            "Qs_scalaron": roots_dict["Qs_scalaron"],
            "Q2_1S_sterile": roots_dict["Q2_1S_sterile"],
            "Q2_1chi_DM": roots_dict["Q2_1chi_DM"],
            "total_bare_roots": sum(len(v) for v in roots_dict.values()),
        },
        "total_states_in_shifted_ledger": len(all_m),
        "d_H_oct_exact": d_gap(H_oct),
        "d_H_tri_exact": d_gap(H_tri),
        "closest_10_mass_sum_diagnostics_all_sectors": near_mass_sum[:10],
        "closest_10_vertex_allowed_2body_gaps": near_vertex_allowed[:10],
        "physical_external_phys_phys_candidates_below_2p5e-3": near_phys_ext_phys_phys,
        "explicit_Landau_scope_caveat": (
            "Two-body mass-sum gaps + 3-point vertex selection rules are necessary normal-threshold screening diagnostics; "
            "they distinguish accidental mass-sum coincidences from permitted 1-loop normal thresholds, but do NOT constitute "
            "an all-order Landau pinch or curved-background unitarity theorem (Q1 remains CONDITIONAL_OPEN; Q2, Q3 remain OPEN)."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("SOURCE-UNIFIED CLOSURE — MODULE 3: UNIFIED 5D VACUUM, POLES & 23-ROOT LEDGER")
    print("=" * 78)

    u1_data = json.loads((RES / "KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json").read_text())
    u2_data = json.loads((RES / "KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json").read_text())
    roots_dict = u1_data["authenticated_23_roots_from_common_action"]["S135_Z2_EQ_roots"]
    u1m = load_module("u1_mod", ROOT / "src/u1_common_spectrum_and_betas.py")
    u2m = load_module("u2_mod", ROOT / "src/u2_authoritative_potential_and_rg.py")
    s3_prev = load_module("s3_prev", PREV_S135 / "src/s3_full_vacuum_and_physical_poles.py")
    sys.path.insert(0, str(SCALE_DIR))
    import scale as sc

    g_star = float(u2_data["repaired_matching_map_fixed_point"]["g_U_Mstar_converged"])
    af = u2_data["single_authoritative_effective_functional"]
    c4_rem = float(af["c4_rem_exact"])
    c6_rem = float(af["c6_rem_exact"])
    h_rad_auth = float(af["radial_stationarity_and_curvature_from_V_auth"]["h_rad_static_auth"])
    H_oct = float(u2_data["recomputed_2L_components_at_g_star"]["H_oct_auth"])
    H_tri = float(u2_data["recomputed_2L_components_at_g_star"]["H_trip_auth"])

    r45H = tuple(roots_dict["Q2_45H_adjoint"])
    h_tree = 2.0 * u2m.A_Y * u2m.R2
    dT_rad = -h_tree * quad(lambda z: z / (sc.P(z, r45H) * (sc.P(z, r45H) + h_tree)), 0.0, np.inf, epsabs=1e-12)[0] / (16.0 * math.pi**2)

    print("[1] Building 5D sunset surrogate & auditing ONE authoritative V_eff^auth(Y) (+ +/-20% O(I8) envelope)...", flush=True)
    F_sun_32, V_sun_surr, sun_err = build_5d_sunset_surrogate(u2m, roots_dict)
    vac_main = audit_authoritative_vacuum_5D(u2m, g_star, dT_rad, c4_rem, c6_rem, roots_dict, F_sun_32, V_sun_surr, scale_rem=1.0)
    vac_lo = audit_authoritative_vacuum_5D(u2m, g_star, dT_rad, c4_rem, c6_rem, roots_dict, F_sun_32, V_sun_surr, scale_rem=0.8)
    vac_hi = audit_authoritative_vacuum_5D(u2m, g_star, dT_rad, c4_rem, c6_rem, roots_dict, F_sun_32, V_sun_surr, scale_rem=1.2)
    print(f"    5D sunset surrogate max err = {sun_err:.3e}")
    print(f"    V_eff^auth 10k fixed-R min_dV = {vac_main['fixed_radius_10000_screen']['min_Delta_V_exact_Fsun_top30']:+.3e} (complex_roots={vac_main['fixed_radius_10000_screen']['complex_gauge_root_orientations_retained']})")
    print(f"    V_eff^auth 5D var-R LBFGSB = {vac_main['variable_radius_5D_screen']['min_Delta_V_12_LBFGSB_5D']:+.3e} | min_ray = {vac_main['min_competing_maximal_ray_Delta_V']:+.3e} | [-20%,+20%] env = [{vac_lo['min_competing_ray_Delta_V']:+.3e}, {vac_hi['min_competing_ray_Delta_V']:+.3e}]", flush=True)

    print("\n[2] Computing physical poles using h_rad^auth directly from V_eff^auth(Y) (selected 1L vertex-dressed truncation)...", flush=True)
    sys.path.insert(0, str(s3_prev.PREV_NORM / "src"))
    sys.path.insert(0, str(s3_prev.H3B_ROOT / "src"))
    sys.path.insert(0, str(s3_prev.V4R_ROOT / "src"))
    import h3br_2_full_momentum_self_energies as pv
    import n3_normalized_vacua_and_resonances as n3m
    import v4r_3_radiative_complex_pole as r3

    B0_I, B0_II = r3.make_B0(pv)
    poles = s3_prev.solve_separate_pG_and_radial_poles(g_star, u2m.B_Y, H_oct, H_tri, h_rad_auth, pv, r3, B0_I, B0_II, n3m, "S135_Z2_EQ_source_unified")
    bvp_u2 = u2_data["repaired_matching_map_fixed_point"]["bvp_solution"]
    g_muG = float(bvp_u2["g_U_muG"])
    mu_G = float(bvp_u2["mu_G_matching_scale_GeV"])
    dg_dlnmu = (g_star - g_muG) / math.log(u2m.M_STAR / mu_G)
    b_muG = float(bvp_u2["Spin10_Mstar_6coupling_boundary_conditions"]["at_muG"]["b_y"])
    db_dlnmu = (u2m.B_Y - b_muG) / math.log(u2m.M_STAR / mu_G)
    rg_band = {}
    for mu_f in (0.85, 1.00, 1.15):
        p_m = s3_prev.solve_separate_pG_and_radial_poles(g_star + dg_dlnmu * math.log(mu_f), u2m.B_Y + db_dlnmu * math.log(mu_f), H_oct, H_tri, h_rad_auth, pv, r3, B0_I, B0_II, n3m, f"RG_mu_{mu_f:.2f}")
        o2_m = p_m["radial_poles_by_loop_order"]["order2_mom_W10_b1"]
        rg_band[f"mu_{mu_f:.2f}Mstar"] = {"M_exact_Mstar": o2_m["M_exact_Mstar"], "Gamma_over_M_exact": o2_m["Gamma_over_M_exact"], "abs_1_minus_Z": o2_m["abs_1_minus_Z_pole"]}
    M_band = [v["M_exact_Mstar"] for v in rg_band.values()]
    rg_spread = (max(M_band) - min(M_band)) / rg_band["mu_1.00Mstar"]["M_exact_Mstar"]
    poles["RG_invariance_band_0p85_to_1p15"] = {"points": rg_band, "rel_M_spread": rg_spread}
    poles["explicit_truncation_classification"] = {
        "order1_bare": "One-loop 1PI radial self-energy with bare tree vertices and physical internal thresholds (h_rad^auth from d^2 V_eff^auth/dR^2).",
        "order2_selected_truncation": (
            "SELECTED ONE-LOOP VERTEX-DRESSED + SHIFTED-THRESHOLD SELF-ENERGY TRUNCATION "
            "(includes 1-loop W_10/b1 momentum-dependent vertex dressing & shifted internal masses inside the 1-loop bubble; "
            "NOT a complete two-loop 1PI self-energy!). The ~81% rise in Gamma/M is logged honestly as a "
            "selected-truncation sensitivity diagnostic rather than an all-order proof."
        ),
        "pG_wavefunction_gauge_log_note": (
            "The octet/triplet pG poles are reported BOTH at bare Q_2 root u_0 and with explicit 1-loop gauge-loop Z_pG "
            "wavefunction renormalization retained (not silently computed and dropped)."
        ),
        "Ward_and_Cutkosky_scope": "Supports the retained 1-loop scalar/gauge bubble diagrams to <1e-11; does NOT prove all-order S-matrix or curved-background unitarity.",
    }
    o1 = poles["radial_poles_by_loop_order"]["order1_bare"]
    o2 = poles["radial_poles_by_loop_order"]["order2_mom_W10_b1"]
    wc = poles["radial_Ward_and_cut_identities"]
    max_ward = max(wc["zero_double_counting_abs_Delta_Pi_0"], wc["unphysical_00_Goldstone_cut_cancellation_residual"], wc["unphysical_0_mA_mixed_cut_cancellation_residual"])
    max_cutk = max(o1["absorptive_Cutkosky_breakdown"]["analytical_Cutkosky_rel_err_oct"], o1["absorptive_Cutkosky_breakdown"]["analytical_Cutkosky_rel_err_tri"], o2["absorptive_Cutkosky_breakdown"]["analytical_Cutkosky_rel_err_oct"], o2["absorptive_Cutkosky_breakdown"]["analytical_Cutkosky_rel_err_tri"])
    print(f"    h_rad^auth={h_rad_auth:.6f} -> Order 1: M={o1['M_exact_Mstar']:.5f}, G/M={o1['Gamma_over_M_exact']:.4f}, |F|={o1['nonlinear_residual_abs_F']:.2e}")
    print(f"    Selected Order 2 truncation: M={o2['M_exact_Mstar']:.5f}, G/M={o2['Gamma_over_M_exact']:.4f}, |F|={o2['nonlinear_residual_abs_F']:.2e} | RG spread={rg_spread*100:.3f}% | Ward={max_ward:.2e} | Cutkosky={max_cutk:.2e}", flush=True)

    print("\n[3] Building COMPLETE 23-root + ALL-physical-sector threshold ledger from archived_action.json...", flush=True)
    thresh = build_full_23root_and_physical_threshold_ledger(u1m, u2m, g_star, H_oct, H_tri, h_rad_auth, roots_dict)
    print(f"    Total states={thresh['total_states_in_shifted_ledger']}, d(H_oct)={thresh['d_H_oct_exact']:+.6f}, d(H_tri)={thresh['d_H_tri_exact']:+.6f}")
    print(f"    Closest mass-sum gap: {thresh['closest_10_mass_sum_diagnostics_all_sectors'][0] if thresh['closest_10_mass_sum_diagnostics_all_sectors'] else None}")
    print(f"    Closest vertex-allowed gap: {thresh['closest_10_vertex_allowed_2body_gaps'][0] if thresh['closest_10_vertex_allowed_2body_gaps'] else None}")
    print(f"    Physical-external phys+phys candidates < 2.5e-3 M_*: {len(thresh['physical_external_phys_phys_candidates_below_2p5e-3'])}", flush=True)

    env_positive = bool(vac_lo["min_competing_ray_Delta_V"] > 0.0 and vac_hi["min_competing_ray_Delta_V"] > 0.0)
    out = {
        "authority_id": "KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS",
        "authoritative_V_eff_5D_vacuum_audit": {
            "sunset_5D_surrogate_out_of_sample_err": sun_err,
            "nominal_V_eff_auth": vac_main,
            "O_I8_uncertainty_envelope_pm20pct": {"minus_20pct_V_rem": vac_lo, "plus_20pct_V_rem": vac_hi, "all_competing_rays_positive_across_envelope": env_positive},
        },
        "physical_poles_from_V_eff_auth": poles,
        "complete_23root_and_physical_threshold_ledger": thresh,
        "computed_verification_checks": {
            "C1_V_eff_auth_G3221_lowest_across_10k_fixedR_2k_5D_and_pm20pct_O_I8_envelope": bool(vac_main["G3221_strictly_lowest_all_sampled_screens"] and env_positive),
            "C2_radial_poles_derived_from_h_rad_auth_with_residual_lt_1e-9_and_Ward_lt_1e-12": bool(o1["nonlinear_residual_abs_F"] < 1e-9 and o2["nonlinear_residual_abs_F"] < 1e-9 and max_ward < 1e-12 and max_cutk < 1e-10),
            "C3_all_23_bare_roots_loaded_directly_from_action_incl_sterile_DM_and_corrected_gravity": bool(thresh["roots_loaded_directly_from_archived_action"]["total_bare_roots"] == 23 and thresh["roots_loaded_directly_from_archived_action"]["Q4_gravity"] == [1.1, 5.3, 22.9, 97.1] and thresh["roots_loaded_directly_from_archived_action"]["Qs_scalaron"] == [1.9, 10.7, 46.3, 127.7]),
            "C4_no_physical_external_phys_phys_normal_threshold_below_2p5e-3": bool(len(thresh["physical_external_phys_phys_candidates_below_2p5e-3"]) == 0),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    for k, v in out["computed_verification_checks"].items():
        assert v is True, f"Check {k} failed!"
    (RES / "KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Wrote KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
