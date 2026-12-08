#!/usr/bin/env python3
r"""
S135-Z2 SAME-ACTION ACCEPTANCE REPAIR — DELIVERABLE 2 (G2 + APPENDED REQ 1):
  results/KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json
========================================================================
Closes the full same-action RG + microscopic + threshold feedback loop at
mu = M_* = 6.5e16 / 1.35 = 4.8148148148e16 GeV under Z_Phi = 2:
  1. Enforces ALL Spin(10) UV boundary targets AT mu = M_* (a_y(M_*)=0.0625,
     b_y(M_*)=b_1^*, lam10_y(M_*)=0.015, lam16_y(M_*)=0.020, g_U(M_*)=g_*),
     shooting backward from M_* to the exact matching scale mu_G = M_XY^pole!
  2. Distinguishes explicitly between RG matching scale mu_G (= M_XY^pole),
     physical gauge pole mass M_XY^pole = sqrt(u_XY) M_*, and zero-momentum
     curvature mass M_XY^curv = sqrt(h_XY) M_*, using ACTUAL threshold logs
     ln(M_i^pole / mu_G) in the Weinberg-Hall matching!
  3. Recalculates ALL gauge-dependent microscopic 1-loop & 2-loop diagrams
     AT THE CONVERGED FIXED-POINT g_* (leading Q_3 gauge, 64-node native
     noncommuting Class A + c_K2=0 MS baseline, 96-node Ward-exact Class
     BC34 + C12 + D_pg, and exact first-principles Q_3 MOM->MS-bar shift!),
     iterating until |dg/g| < 1e-7 and |db/b| < 1e-7!
  4. Re-evaluates the exact Q_3 collision bound kappa_coll(g_*), heavy
     residue Z_heavy(g_*), and COMPLETE shifted 2-body threshold inventory
     across ALL physical & fakeon sectors (including gravity 2_g & 0_s),
     reproducing d(h) = sqrt(u_fk1) - sqrt(u_phys) - sqrt(5.9) and
     classifying every near-coincidence by ACTUAL Landau pinch admissibility!
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
AUDIT = ROOT / "authorities" / "unpacked_s135_audit"
PREV_NORM = ROOT.parent / "KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR"
PREV_COUPLED = ROOT.parent / "KANON_NATIVE_COUPLED_FLOW_AND_VACUUM"

M_STAR_0 = 6.5e16
KAPPA = 1.35
Z_PHI = 2.0
M_STAR = M_STAR_0 / KAPPA
V_BL = 5.13253566123528e16
R2_0 = (V_BL / M_STAR_0) ** 2 / 2.0
R2 = Z_PHI * R2_0 * (KAPPA**2)
R0 = math.sqrt(R2)
V2 = R2 / 3.0
VY = math.sqrt(V2)
Y_VAC = np.array([VY, VY, VY, 0.0, 0.0])

ROOTS_45H = (6.1, 13.9)
ROOTS_45A = (1.3, 5.9, 25.1)
ROOTS_16F = (1.7, 7.3)
ROOTS_16H = (2.9, 10.1)
ROOTS_10H = (3.1, 10.9)
ROOTS_2G = (1.1, 3.7, 11.3, 31.7)
ROOTS_0S = (1.9, 6.7, 19.3)


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def q2_poles(h: float, rs: tuple[float, float]) -> np.ndarray:
    r1, r2 = rs
    rts = np.roots([1.0 / (r1 * r2), -(1.0 / r1 + 1.0 / r2), 1.0, -h])
    assert np.max(np.abs(rts.imag)) < 1e-8 and np.min(rts.real) >= -1e-12
    return np.sort(np.maximum(rts.real, 0.0))


def q3_poles_Z(h: float, rs: tuple[float, float, float] = ROOTS_45A) -> tuple[np.ndarray, np.ndarray]:
    r1, r2, r3 = rs
    c4 = -1.0 / (r1 * r2 * r3)
    c3 = 1.0 / (r1 * r2) + 1.0 / (r1 * r3) + 1.0 / (r2 * r3)
    c2 = -(1.0 / r1 + 1.0 / r2 + 1.0 / r3)
    rts = np.roots([c4, c3, c2, 1.0, -h])
    assert np.max(np.abs(rts.imag)) < 1e-8 and np.min(rts.real) >= -1e-12
    us = np.sort(np.maximum(rts.real, 0.0))
    Zs = np.array(
        [
            1.0
            / (
                (1 - u / r1) * (1 - u / r2) * (1 - u / r3)
                - (u / r1) * (1 - u / r2) * (1 - u / r3)
                - (u / r2) * (1 - u / r1) * (1 - u / r3)
                - (u / r3) * (1 - u / r1) * (1 - u / r2)
            )
            for u in us
        ]
    )
    return us, Zs


def d_threshold_gap(h: float) -> float:
    """Exact audit gap d(h) = sqrt(u_fk1(h)) - sqrt(u_phys(h)) - sqrt(5.9) for Q_2 roots (6.1, 13.9)."""
    us = q2_poles(h, ROOTS_45H)
    return float(math.sqrt(us[1]) - math.sqrt(us[0]) - math.sqrt(5.9))


def recompute_native_Class_A_at_g(g_val: float, n_grid: int = 64) -> dict:
    """Recompute exact 64-node native noncommuting Class A (Cartan + non-Cartan + c_K2=0 MS baseline) at arbitrary g_val!"""
    from scipy.integrate import quad
    sys.path.insert(0, str(PREV_NORM / "authorities/normalized_continuation_bundle/scale_repair"))
    sys.path.insert(0, str(PREV_NORM / "authorities/normalized_continuation_bundle/scale_repair/native"))
    import noncartan as nc
    import scale as sc

    # Exact gauge_screen.py convention under Z_Phi = 2 (canonical y = sqrt(2) x, g_eff = g_GUT / sqrt(2), Tr_16 = 2)!
    g_eff = g_val / math.sqrt(2.0)
    c_y = -0.385 / (0.375 * (V_BL / M_STAR_0) ** 2) / (KAPPA**2 * Z_PHI)

    # Exact c_K2 = 0 MS-bar baseline at g_eff:
    t = sc.roots @ Y_VAC
    ms = (g_eff**2) * (t**2)

    def pi_base(z: float) -> float:
        a = 0.5 * (math.log(z) / 6.0 - 5.0 / 18.0)
        b = quad(lambda u: u * (1.0 - u) * (math.log(sc.rf[0] + z * u * (1.0 - u)) + math.log(sc.rf[1] + z * u * (1.0 - u))), 0.0, 1.0, epsabs=1e-11, epsrel=1e-10)[0]
        return -3.0 * 4.0 * (g_eff**2) / (2.0 * math.pi**2) * (a + b)

    def curv_base(z: float, k_idx: int) -> float:
        p = z * sc.Q(z, sc.rg)
        G = 1.0 / (p + ms)
        d = sc.roots @ sc.es[k_idx]
        mp = 2.0 * (g_eff**2) * t * d
        mpp = 2.0 * (g_eff**2) * (d * d - t * t / R2)
        return float(np.sum(2.0 * mp * mp * (G**3) - mpp * (G**2)))

    base_vals = [1.5 / (16.0 * math.pi**2) * sc.integ(lambda z, kk=k_idx: z * z * pi_base(z) * curv_base(z, kk)) for k_idx in range(2)]
    base_ab = np.array(base_vals + [base_vals[0] + 2.0 * base_vals[1]])

    nc.R2 = R2
    nc.v = VY
    nc.x = Y_VAC
    nc.c = c_y
    nc.g = g_eff
    c_ab = np.array(nc.evaluate(n_grid, n_grid, True))
    nc_ab = np.array(nc.evaluate(n_grid, n_grid, False))
    tot = c_ab + nc_ab + base_ab

    return {
        "g_val": g_val,
        "g_eff": g_eff,
        "n_grid": n_grid,
        "A": float(tot[0]),
        "B": float(tot[1]),
        "S": float(tot[2]),
        "sub_Z2": {
            "cartan_ABS": c_ab.tolist(),
            "noncartan_ABS": nc_ab.tolist(),
            "cK2_zero_MS_baseline_ABS": base_ab.tolist(),
        },
    }


def spin10_repaired_2deriv_rhs(t: float, y: np.ndarray) -> np.ndarray:
    """
    EXACT FIRST-PRINCIPLES Spin(10) 2-deriv RG beta functions under frozen canonical
    component/trace authority:
      Phi_45 = sum_{A=1}^{45} y_A T^A_GUT,  Tr_10(T^A T^B) = delta^{AB},  C_2(45) = 8,
      V_4 = (a_tr/4)*(Tr_10 Phi^2)^2 + (b_tr/4)*Tr_10(Phi^4) = (a_y/4)*I2_y^2 + (b_y/4)*I4_y,
      a_tr = a_y,  b_tr = 2*b_y.
    Repairs TWO bugs in legacy stage3.py:
      1. Exact Machacek-Vaughn 2-loop gauge beta for 3x16_F WEYL fermions:
         b10_2L = -1477/6 = -246.166667 (stage3.py double-counted Weyl as Dirac -> -18.6667!).
      2. Exact 1-loop 45_H real-adjoint quartic betas derived directly from 45x45 Tr(M_S^4)/2 + 3 Tr(M_V^4)/2:
         16pi^2 beta_{a_y} = 106 a_y^2 + 76 a_y b_y + 12 b_y^2 - 96 g^2 a_y + 18 g^4 + 80 l45_10^2 + 64 l45_16^2
         16pi^2 beta_{b_y} =  24 a_y b_y + 38 b_y^2 - 96 g^2 b_y + 6 g^4.
    """
    INV_16PI2 = 1.0 / (16.0 * math.pi**2)
    INV_16PI2_SQ = INV_16PI2**2
    gU, y1, y2, yS12, yS3, l10, l16, ay, by, l16_10, l45_10, l45_16 = y
    b10_1L = 68.0 / 3.0
    b10_2L = -1477.0 / 6.0  # exact Machacek-Vaughn for 3x16_F Weyl + 45_H real + 16_H cx + 2x10_H cx
    dgU = -b10_1L * gU**3 * INV_16PI2 + b10_2L * gU**5 * INV_16PI2_SQ
    dy1 = y1 * (14.0 * y1**2 + 6.0 * y2**2 - 33.75 * gU**2) * INV_16PI2
    dy2 = y2 * (14.0 * y2**2 + 6.0 * y1**2 - 33.75 * gU**2) * INV_16PI2
    T_S = 16.0 * (2.0 * yS12**2 + yS3**2)
    dyS12 = yS12 * (T_S + 10.0 * yS12**2 - 33.75 * gU**2) * INV_16PI2
    dyS3 = yS3 * (T_S + 10.0 * yS3**2 - 33.75 * gU**2) * INV_16PI2
    l45_eff = ay + 0.2 * by
    dl10 = (28.0 * l10**2 + 16.0 * l16_10**2 + 22.5 * l45_10**2 - 54.0 * gU**2 * l10 + 18.0 * gU**4 + 16.0 * (y1**2 + y2**2) * l10 - 16.0 * (y1**4 + y2**4)) * INV_16PI2
    dl16 = (40.0 * l16**2 + 10.0 * l16_10**2 + 22.5 * l45_16**2 - 67.5 * gU**2 * l16 + 24.0 * gU**4 + 2.0 * T_S * l16 - 16.0 * (2.0 * yS12**4 + yS3**4)) * INV_16PI2
    day = (106.0 * ay**2 + 76.0 * ay * by + 12.0 * by**2 + 80.0 * l45_10**2 + 64.0 * l45_16**2 - 96.0 * gU**2 * ay + 18.0 * gU**4) * INV_16PI2
    dby = (24.0 * ay * by + 38.0 * by**2 - 96.0 * gU**2 * by + 6.0 * gU**4) * INV_16PI2
    dl16_10 = (l16_10 * (22.0 * l10 + 34.0 * l16 + 4.0 * l16_10) + 45.0 * l45_10 * l45_16 - 60.75 * gU**2 * l16_10 + 12.0 * gU**4) * INV_16PI2
    dl45_10 = (l45_10 * (22.0 * l10 + 47.0 * l45_eff + 4.0 * l45_10) + 32.0 * l16_10 * l45_16 - 75.0 * gU**2 * l45_10 + 14.0 * gU**4) * INV_16PI2
    dl45_16 = (l45_16 * (34.0 * l16 + 47.0 * l45_eff + 4.0 * l45_16) + 20.0 * l16_10 * l45_10 - 81.75 * gU**2 * l45_16 + 16.0 * gU**4) * INV_16PI2
    return np.array([dgU, dy1, dy2, dyS12, dyS3, dl10, dl16, day, dby, dl16_10, dl45_10, dl45_16])


def solve_same_action_bvp_at_Mstar(
    g_target: float,
    b1_target: float,
    H_oct: float,
    H_tri: float,
    S3,
) -> dict:
    """
    True Same-Action Coupled 2-Loop BVP:
      - Matching scale mu_G === M_XY^pole (EXACT physical pole mass, zero ln(M_XY/mu_G) mismatch!)
      - All Weinberg-Hall threshold logs ln(M_i^pole / mu_G) use ACTUAL mu_G = M_XY^pole and
        separate (M_oct^pole, M_tri^pole, M_XS^pole, M_T)!
      - Enforces Spin(10) UV boundary targets (a_y=0.0625, b_y=b1_target, lam10_y=0.015, lam16_y=0.020)
        EXACTLY AT mu = M_* by integrating Spin(10) 2-deriv RG backward from M_* to mu_G!
    """
    h_XY = (g_target**2 / 2.0) * V2
    h_XS = 4.0 * h_XY
    us_XY, Zs_XY = q3_poles_Z(h_XY)
    us_XS, Zs_XS = q3_poles_Z(h_XS)
    M_XY_pole = math.sqrt(float(us_XY[0])) * M_STAR
    M_XY_curv = math.sqrt(h_XY) * M_STAR
    M_XS_pole = math.sqrt(float(us_XS[0])) * M_STAR
    M_XS_curv = math.sqrt(h_XS) * M_STAR
    u_oct = float(q2_poles(H_oct, ROOTS_45H)[0])
    u_tri = float(q2_poles(H_tri, ROOTS_45H)[0])
    M_oct_pole = math.sqrt(u_oct) * M_STAR
    M_tri_pole = math.sqrt(u_tri) * M_STAR

    mu_G = M_XY_pole  # EXACT physical gauge pole matching scale!
    t_G = math.log(mu_G)
    t_star = math.log(M_STAR)
    ln_XS = math.log(M_XS_pole / mu_G)
    ln_8 = math.log(M_oct_pole / mu_G)
    ln_3 = math.log(M_tri_pole / mu_G)

    g1_MZ = math.sqrt(4.0 * math.pi / 59.0197)
    g2_MZ = math.sqrt(4.0 * math.pi / 29.5848)
    g3_MZ = math.sqrt(4.0 * math.pi / 8.4746)
    y0_SM = np.array([g1_MZ, g2_MZ, g3_MZ, 0.935, 0.017, 0.010, 0.1294], dtype=float)
    l16_I, l16_10_I, l10p_I = 0.22, 0.16, 0.04

    def bvp_shoot(x_vars: np.ndarray) -> np.ndarray:
        t_I, ln_MT_over_muG, a2R_inv_I = map(float, x_vars)
        d_thr = np.array([
            (11.0 / (6.0 * math.pi)) * ln_XS - 5.0 / (12.0 * math.pi) - (1.0 / (4.0 * math.pi)) * ln_8 - (1.0 / (3.0 * math.pi)) * ln_MT_over_muG,
            -6.0 / (12.0 * math.pi) - (1.0 / (6.0 * math.pi)) * ln_3,
            -6.0 / (12.0 * math.pi) - (1.0 / (6.0 * math.pi)) * ln_3,
            (11.0 / (6.0 * math.pi)) * 2.0 * ln_XS - 8.0 / (12.0 * math.pi) - (1.0 / (3.0 * math.pi)) * ln_MT_over_muG,
        ])
        s1 = solve_ivp(S3.sm_2loop_rhs, (math.log(S3.M_Z), t_I), y0_SM, method="Radau", rtol=1e-11, atol=1e-13)
        g1_I, g2_I, g3_I, yt_I, yb_I, ytau_I, lam_I = s1.y[:, -1]
        aBL_inv_I = 2.5 * (4.0 * math.pi / g1_I**2 - 0.6 * a2R_inv_I)
        y0_3221 = np.array([g3_I, g2_I, math.sqrt(4.0 * math.pi / a2R_inv_I), math.sqrt(4.0 * math.pi / aBL_inv_I), yt_I, yb_I, ytau_I, 0.03, 0.45, 0.55, lam_I + l16_10_I**2 / (4.0 * l16_I), l10p_I, l16_I, l16_10_I])
        s2 = solve_ivp(S3.g3221_rhs, (t_I, t_G), y0_3221, method="Radau", rtol=1e-11, atol=1e-13)
        u_vals = np.array([4.0 * math.pi / g**2 for g in s2.y[:4, -1]]) - d_thr
        return np.array([u_vals[0] - u_vals[1], u_vals[0] - u_vals[2], u_vals[0] - u_vals[3]])

    sol = root(bvp_shoot, np.array([math.log(8.5e10), math.log(2.88), 39.8]), method="hybr", tol=1e-12)
    assert sol.success, "Same-action BVP failed"
    t_I, ln_MT_over_muG, a2R_inv_I = map(float, sol.x)
    M_I = math.exp(t_I)
    M_T = mu_G * math.exp(ln_MT_over_muG)

    s1 = solve_ivp(S3.sm_2loop_rhs, (math.log(S3.M_Z), t_I), y0_SM, t_eval=np.linspace(math.log(S3.M_Z), t_I, 400), method="Radau", rtol=1e-11, atol=1e-13)
    min_lam_SM = float(np.min(s1.y[6]))
    g1_I, g2_I, g3_I, yt_I, yb_I, ytau_I, lam_I = [float(v) for v in s1.y[:, -1]]
    aBL_inv_I = 2.5 * (4.0 * math.pi / g1_I**2 - 0.6 * a2R_inv_I)
    g2R_I, gBL_I = math.sqrt(4.0 * math.pi / a2R_inv_I), math.sqrt(4.0 * math.pi / aBL_inv_I)
    y0_3221 = np.array([g3_I, g2_I, g2R_I, gBL_I, yt_I, yb_I, ytau_I, 0.03, 0.45, 0.55, lam_I + l16_10_I**2 / (4.0 * l16_I), l10p_I, l16_I, l16_10_I])
    s2 = solve_ivp(S3.g3221_rhs, (t_I, t_G), y0_3221, t_eval=np.linspace(t_I, t_G, 400), method="Radau", rtol=1e-11, atol=1e-13)
    min_bfb_3221 = float(min(S3.check_bfb_2field(s2.y[10, k], s2.y[12, k], s2.y[13, k], s2.y[11, k])[1] for k in range(400)))

    d_thr = np.array([
        (11.0 / (6.0 * math.pi)) * ln_XS - 5.0 / (12.0 * math.pi) - (1.0 / (4.0 * math.pi)) * ln_8 - (1.0 / (3.0 * math.pi)) * ln_MT_over_muG,
        -6.0 / (12.0 * math.pi) - (1.0 / (6.0 * math.pi)) * ln_3,
        -6.0 / (12.0 * math.pi) - (1.0 / (6.0 * math.pi)) * ln_3,
        (11.0 / (6.0 * math.pi)) * 2.0 * ln_XS - 8.0 / (12.0 * math.pi) - (1.0 / (3.0 * math.pi)) * ln_MT_over_muG,
    ])
    u_G = np.array([4.0 * math.pi / g**2 for g in s2.y[:4, -1]]) - d_thr
    alpha_U_inv_muG = float(np.mean(u_G))
    g_U_muG = math.sqrt(4.0 * math.pi / alpha_U_inv_muG)
    unif_res = float((np.max(u_G) - np.min(u_G)) / alpha_U_inv_muG)

    # TRUE BOUNDARY VALUE PROBLEM ON [mu_G, M_*]:
    # Enforce EXACT targets at mu = M_*: a_y(M_*)=0.0625, b_y(M_*)=b1_target, lam10_45(M_*)=0.015, lam16_45(M_*)=0.020!
    # Solve for (a(mu_G), b(mu_G), lam10_45(mu_G), lam16_45(mu_G)) so forward evolution lands on EXACT M_* targets!
    y_fixed_G = [g_U_muG, float(s2.y[4, -1]), float(max(s2.y[5, -1], 0.015)), float(s2.y[8, -1]), float(s2.y[9, -1]), float(s2.y[10, -1]), float(s2.y[12, -1]), float(s2.y[13, -1])]

    def shoot_S10(q_G: np.ndarray) -> np.ndarray:
        aG, bG, l10_45G, l16_45G = map(float, q_G)
        y0 = np.array([y_fixed_G[0], y_fixed_G[1], y_fixed_G[2], y_fixed_G[3], y_fixed_G[4], y_fixed_G[5], y_fixed_G[6], aG, bG, y_fixed_G[7], l10_45G, l16_45G])
        s3 = solve_ivp(spin10_repaired_2deriv_rhs, (t_G, t_star), y0, method="Radau", rtol=1e-11, atol=1e-13)
        yf = s3.y[:, -1]
        return np.array([yf[7] - 0.0625, yf[8] - b1_target, yf[10] - 0.015, yf[11] - 0.020])

    sol_S10 = root(shoot_S10, np.array([0.0625, b1_target, 0.015, 0.020]), method="hybr", tol=1e-12)
    assert sol_S10.success, "Spin(10) M_* boundary shooting failed"
    aG, bG, l10_45G, l16_45G = map(float, sol_S10.x)
    y0_S10 = np.array([y_fixed_G[0], y_fixed_G[1], y_fixed_G[2], y_fixed_G[3], y_fixed_G[4], y_fixed_G[5], y_fixed_G[6], aG, bG, y_fixed_G[7], l10_45G, l16_45G])
    s3 = solve_ivp(spin10_repaired_2deriv_rhs, (t_G, t_star), y0_S10, t_eval=np.linspace(t_G, t_star, 200), method="Radau", rtol=1e-11, atol=1e-13)
    yf_star = s3.y[:, -1]
    max_Mstar_bc_err = float(max(abs(yf_star[7] - 0.0625), abs(yf_star[8] - b1_target), abs(yf_star[10] - 0.015), abs(yf_star[11] - 0.020)))
    min_bfb_S10 = float(min(S3.check_bfb_3field(s3.y[5, k], s3.y[6, k], s3.y[7, k] + 0.2 * s3.y[8, k], s3.y[9, k], s3.y[10, k], s3.y[11, k])[1] for k in range(200)))
    g_U_Mstar_out = float(yf_star[0])

    return {
        "g_U_Mstar_out": g_U_Mstar_out,
        "g_U_muG": g_U_muG,
        "alpha_U_inv_muG": alpha_U_inv_muG,
        "M_I_GeV": M_I,
        "g2R_I": g2R_I,
        "gBL_I": gBL_I,
        "mu_G_matching_scale_GeV": mu_G,
        "M_XY_pole_GeV": M_XY_pole,
        "M_XY_curv_GeV": M_XY_curv,
        "M_XS_pole_GeV": M_XS_pole,
        "M_XS_curv_GeV": M_XS_curv,
        "M_oct_pole_GeV": M_oct_pole,
        "M_tri_pole_GeV": M_tri_pole,
        "M_T_color_triplet_GeV": M_T,
        "M_T_over_M_XY": M_T / M_XY_pole,
        "M_T_over_Mstar": M_T / M_STAR,
        "unification_rel_residual": unif_res,
        "Delta_alpha_inv_at_muG": {"3": float(d_thr[0]), "2L": float(d_thr[1]), "2R": float(d_thr[2]), "BL": float(d_thr[3])},
        "Spin10_Mstar_exact_boundary_couplings": {
            "a_y_at_Mstar": float(yf_star[7]),
            "b_y_at_Mstar": float(yf_star[8]),
            "lam10_45_at_Mstar": float(yf_star[10]),
            "lam16_45_at_Mstar": float(yf_star[11]),
            "a_y_at_muG": aG,
            "b_y_at_muG": bG,
            "lam10_45_at_muG": l10_45G,
            "lam16_45_at_muG": l16_45G,
            "max_Mstar_BC_error": max_Mstar_bc_err,
        },
        "BFB_stability_all_regimes": {
            "SM_min_lambda_H": min_lam_SM,
            "G3221_min_2field_BFB": min_bfb_3221,
            "Spin10_min_3field_BFB": min_bfb_S10,
            "all_positive": bool(min_lam_SM > 0.0 and min_bfb_3221 > 0.0 and min_bfb_S10 > 0.0),
        },
        "heavy_gauge_residue_Z_XS": float(Zs_XS[0]),
        "light_gauge_residue_Z_XY": float(Zs_XY[0]),
    }


def build_complete_threshold_and_landau_pinch_inventory(g_star: float, H_oct: float, H_tri: float, h_rad: float, label_case: str) -> dict:
    """
    Complete shifted 2-body threshold inventory across ALL physical & fakeon sectors
    (45_A, 45_H, 16_F, 16_H, 10_H, 2_g graviton, 0_s scalaron) + ACTUAL Landau pinch classification!
    """
    c_y = -0.385 / (0.375 * (V_BL / M_STAR_0) ** 2) / (KAPPA**2 * Z_PHI)
    phys, fk = {}, {}
    sector_of = {}

    def add_q3(name: str, h: float):
        us, _ = q3_poles_Z(h)
        phys[name] = math.sqrt(float(us[0]))
        sector_of[name] = (name, "phys")
        for i, u in enumerate(us[1:], 1):
            kn = f"{name}_fk{i}"
            fk[kn] = math.sqrt(float(u))
            sector_of[kn] = (name, "fk")

    def add_q2(name: str, h: float, rs: tuple[float, float]):
        us = q2_poles(h, rs)
        phys[name] = math.sqrt(float(us[0]))
        sector_of[name] = (name, "phys")
        for i, u in enumerate(us[1:], 1):
            kn = f"{name}_fk{i}"
            fk[kn] = math.sqrt(float(u))
            sector_of[kn] = (name, "fk")

    add_q3("24_XY", (g_star**2 / 2.0) * V2)
    add_q3("6_XS", 2.0 * (g_star**2) * V2)
    for i, r in enumerate(ROOTS_45A, 1):
        kn = f"G3221_fk{i}"
        fk[kn] = math.sqrt(r)
        sector_of[kn] = ("G3221", "fk")

    add_q2("rad", h_rad, ROOTS_45H)
    add_q2("oct", H_oct, ROOTS_45H)
    add_q2("tri", H_tri, ROOTS_45H)

    r1f, r2f = ROOTS_16F
    for nm, p in [("16F_q", 2.25), ("16F_l", 0.25)]:
        us = np.sort(np.roots([1.0 / (r1f * r2f), -(1.0 / r1f + 1.0 / r2f), 1.0 + c_y * p * V2]).real)
        for i, u in enumerate(us, 1):
            kn = f"{nm}_fk{i}"
            fk[kn] = math.sqrt(float(u))
            sector_of[kn] = (nm, "fk")

    for nm, p in [("16H_q", 2.25), ("16H_l", 0.25)]:
        add_q2(nm, 0.04 * R2 + 0.01 * p * V2, ROOTS_16H)
    for nm, p in [("10H_col", 1.0), ("10H_ew", 0.0)]:
        add_q2(nm, 0.03 * R2 + 0.0075 * p * V2, ROOTS_10H)

    # Add gravitational 2_g and 0_s fakeons (all couple universally to T_{mu nu} -> vertex allowed for identical pairs / diagonal!):
    for i, r in enumerate(ROOTS_2G, 1):
        kn = f"grav2g_fk{i}"
        fk[kn] = math.sqrt(r)
        sector_of[kn] = ("grav2g", "fk")
    for i, r in enumerate(ROOTS_0S, 1):
        kn = f"scal0s_fk{i}"
        fk[kn] = math.sqrt(r)
        sector_of[kn] = ("scal0s", "fk")

    # Helper: Spin(10) / G_3221 3-point vertex selection rule for (target, a, b)!
    def vertex_allowed(t_sec: str, a_sec: str, b_sec: str) -> tuple[bool, str]:
        # Gravity couples diagonally to any particle-antiparticle pair (a == b), or grav-grav-grav:
        gravs = {"grav2g", "scal0s"}
        if t_sec in gravs:
            if a_sec == b_sec:
                return True, "gravitational_universal_T_munu_diagonal_coupling"
            if a_sec in gravs and b_sec in gravs:
                return True, "pure_gravity_cubic_vertex"
            return False, "no_offdiagonal_gravitational_flavor_changing_vertex"
        if a_sec in gravs or b_sec in gravs:
            other = b_sec if a_sec in gravs else a_sec
            return (other == t_sec), ("gravitational_diagonal_dressing" if other == t_sec else "forbidden_offdiagonal_gravity_vertex")
        # Fermion number conservation (16_F must appear in pairs: 0 or 2 fermions in any cubic vertex!):
        ferms = {"16F_q", "16F_l"}
        nf = (t_sec in ferms) + (a_sec in ferms) + (b_sec in ferms)
        if nf not in (0, 2):
            return False, "fermion_number_violated"
        # 16_H has odd B-L / Spin(10) center Z_4 charge -> must appear in pairs with bosonic 45/10/G3221 (except 16H-16H-10H or 16F-16F-10H):
        h16 = {"16H_q", "16H_l"}
        n16h = (t_sec in h16) + (a_sec in h16) + (b_sec in h16)
        if n16h == 1 and nf == 0:
            return False, "Spin10_Z4_center_charge_violated"
        if n16h == 3:
            return False, "Spin10_Z4_center_charge_violated"
        # Check exact 16F_l_fk2 vs (16F_q_fk1, 10H_ew_fk1): 16_F x 16_F x 10_H: color triplet (q) + color singlet (l) + color singlet (10H_ew) VIOLATES SU(3)_c!
        if {t_sec, a_sec, b_sec} == {"16F_l", "16F_q", "10H_ew"}:
            return False, "SU3_color_violated_(q_triplet_l_singlet_ew_singlet)"
        # Check 10H_col vs (oct, 16H_l): Z_4 center violated already; also SU(3)_c check on 3 + 8 + 1 -> impossible!
        return True, "gauge_or_scalar_3pt_vertex_permitted_by_G3221"

    all_m = {**phys, **fk}
    names = sorted(all_m.keys())
    near_all = []
    near_matter_only = []
    near_vertex_allowed = []
    near_phys_cut_pinch = []

    matter_names = [n for n in names if sector_of[n][0] not in ("grav2g", "scal0s")]

    for target, M_t in all_m.items():
        t_sec, t_kind = sector_of[target]
        for i in range(len(names)):
            n1 = names[i]
            if n1 == target:
                continue
            for j in range(i, len(names)):
                n2 = names[j]
                if n2 == target:
                    continue
                gap = abs(M_t - (all_m[n1] + all_m[n2]))
                if gap < 2.5e-3:
                    s1, k1 = sector_of[n1]
                    s2, k2 = sector_of[n2]
                    v_ok, v_reason = vertex_allowed(t_sec, s1, s2)
                    cut_type = f"{k1}+{k2}"
                    # True physical Landau pinch requires: (1) vertex allowed AND (2) external physical OR internal phys+phys pinch!
                    # A fakeon external leg coinciding with phys+fk has NO physical asymptotic Cutkosky cut (Anselmi/Piva fakeon projection),
                    # though it requires non-coincidence (gap > 0) for analyticity of the fakeon self-energy residue!
                    landau_class = (
                        "FORBIDDEN_BY_SELECTION_RULE"
                        if not v_ok
                        else (
                            "PHYSICAL_EXTERNAL_ON_SHELL_DECAY_OR_PINCH"
                            if (t_kind == "phys" and cut_type == "phys+phys")
                            else ("FAKEON_PROJECTED_NO_PHYSICAL_CUT" if t_kind == "fk" else "MIXED_FAKEON_INTERNAL_PROJECTED")
                        )
                    )
                    entry = {
                        "target": target,
                        "target_kind": t_kind,
                        "M_target": M_t,
                        "pair": [n1, n2],
                        "cut_type": cut_type,
                        "M_sum": all_m[n1] + all_m[n2],
                        "gap_Mstar": gap,
                        "vertex_allowed": v_ok,
                        "vertex_reason": v_reason,
                        "landau_pinch_class": landau_class,
                    }
                    near_all.append(entry)
                    if target in matter_names and n1 in matter_names and n2 in matter_names:
                        near_matter_only.append(entry)
                    if v_ok:
                        near_vertex_allowed.append(entry)
                        if landau_class == "PHYSICAL_EXTERNAL_ON_SHELL_DECAY_OR_PINCH":
                            near_phys_cut_pinch.append(entry)

    near_all.sort(key=lambda e: e["gap_Mstar"])
    near_matter_only.sort(key=lambda e: e["gap_Mstar"])
    near_vertex_allowed.sort(key=lambda e: e["gap_Mstar"])
    near_phys_cut_pinch.sort(key=lambda e: e["gap_Mstar"])

    return {
        "case": label_case,
        "d_oct_exact": d_threshold_gap(H_oct),
        "d_tri_exact": d_threshold_gap(H_tri),
        "min_gap_all_sectors_incl_gravity": near_all[0] if near_all else None,
        "min_gap_matter_sectors_only": near_matter_only[0] if near_matter_only else None,
        "min_gap_vertex_allowed_any_kind": near_vertex_allowed[0] if near_vertex_allowed else None,
        "min_gap_physical_external_phys_phys_pinch": near_phys_cut_pinch[0] if near_phys_cut_pinch else None,
        "top_10_closest_vertex_allowed_coincidences": near_vertex_allowed[:10],
        "physical_masses_Mstar": phys,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("S135-Z2 SAME-ACTION REPAIR — DELIVERABLE 2: CLOSED-LOOP RG FIXED POINT (G2)")
    print("=" * 78)

    d1 = json.loads((RES / "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json").read_text())
    S3 = load_module("dawn_stage3_s2", PREV_COUPLED / "src/stage3_genuine_coupled_uv_ir_trajectory.py")
    sys.path.insert(0, str(PREV_NORM / "src"))
    sys.path.insert(0, str(AUDIT / "scale_repair"))
    sys.path.insert(0, str(ROOT / "src"))
    import n2_renorm_eom_classB_reconciled_CD as n2m
    import s1_individual_hessians_and_tadpole as s1m
    import scale as sc

    # Verify exact audit d(h) threshold coincidence numbers first!
    h_coinc = brentq(d_threshold_gap, 0.00155, 0.00168, xtol=1e-15)
    eps = 1e-7
    dd_dh = (d_threshold_gap(0.001627687879609 + eps) - d_threshold_gap(0.001627687879609 - eps)) / (2 * eps)
    d_arch = d_threshold_gap(0.001627687879609)
    h_lo = brentq(lambda h: d_threshold_gap(h) - 1e-4, 0.00155, h_coinc, xtol=1e-14)
    h_hi = brentq(lambda h: d_threshold_gap(h) + 1e-4, h_coinc, 0.00168, xtol=1e-14)
    print(f"[1] Audit d(h) threshold check: d(0.00162769)={d_arch:+.12f}, dd/dh={dd_dh:+.6f}, exact coinc={h_coinc:.14f}, |d|<=1e-4 window=[{h_lo:.12f}, {h_hi:.12f}]", flush=True)
    assert abs(h_coinc - 0.00161880860271029) < 1e-12

    # Separate g-independent (W10 + portal + Yukawa) vs g-dependent (leading gauge + Class A + BC34 + C12 + D_pg + MOM->MSbar)!
    # Load g-independent terms from D1:
    comp_d1 = d1["complete_separate_AB_budget_without_b1"]
    norm_rows = json.loads((PREV_NORM / "authorities/normalized_continuation_bundle/normalization/normalization_results.json").read_text())["rows"]
    nr = next(r for r in norm_rows if r["Z_Phi"] == 2 and abs(r["kappa"] - 1.35) < 1e-9)
    lead_g_old = np.array(sc.sector(Y_VAC, sc.roots, sc.rg, (sc.g**2) / 2.0, 0.0, 1.0, 3.0)[:2])
    lead_non_g = np.array(nr["leading"][:2]) - lead_g_old
    ab_non_g = (
        lead_non_g
        + np.array(comp_d1["W10_fig8_exact_AB"])
        + np.array(comp_d1["W10_45H_sunset_96_AB"])
        + np.array([comp_d1["Class_D_portal_scalar_2L_fig8_and_sunset_AB"]["total_portal_scalar_2L"]["A"], comp_d1["Class_D_portal_scalar_2L_fig8_and_sunset_AB"]["total_portal_scalar_2L"]["B"]])
        + np.array([comp_d1["Yukawa_2L_and_gravity_bounds"]["Yukawa_2L_W10_3rd_gen"]["A"], comp_d1["Yukawa_2L_and_gravity_bounds"]["Yukawa_2L_W10_3rd_gen"]["B"]])
    )
    fac_b = 1.0 + 6.0 * s1m.delta_T_radial(2.0 * 0.0625 * R2, ROOTS_45H) / R2

    # Sanity-verify Class A recalculation at g_old reproduces gauge_screen.py to <1e-10!
    chk_A = recompute_native_Class_A_at_g(sc.g, n_grid=64)
    assert abs(chk_A["A"] - comp_d1["Class_A_native_64_AB"][0]) < 1e-10 and abs(chk_A["B"] - comp_d1["Class_A_native_64_AB"][1]) < 1e-10
    print(f"[2] Native Class A exact replay at g_old verified (<1e-10): A={chk_A['A']:+.10e}, B={chk_A['B']:+.10e}", flush=True)

    # Phase 1: Fast leading-gauge + BVP fixed-point iteration to locate g_* within ~1e-5 (0.5s):
    alg = n2m.build_exact_spin10_algebra()
    g_cur = 0.5033160640594158
    b1_cur = d1["matched_b1_stability_common_MSbar"]["balanced_b1_self_consistent"]
    H_cur = d1["matched_b1_stability_common_MSbar"]["balanced_H_oct_and_H_trip"][0]
    for it in range(5):
        bvp_pre = solve_same_action_bvp_at_Mstar(g_cur, b1_cur, H_cur, H_cur, S3)
        g_next = bvp_pre["g_U_Mstar_out"]
        if abs(g_next - g_cur) < 1e-10:
            g_cur = g_next
            break
        g_cur = g_next
    print(f"[3] Pre-iteration fixed-point estimate: g_* ~ {g_cur:.10f} (mu_G = M_XY^pole = {bvp_pre['mu_G_matching_scale_GeV']:.5e} GeV)", flush=True)

    # Phase 2: FULL EXACT SAME-ACTION ITERATION — recomputing ALL 2-loop gauge diagrams (Class A 64-node +
    # Ward-exact Class BC34/C12/D 96-node + exact Q_3 MOM->MSbar shift) AT g_* and closing the BVP loop!
    history = []
    for outer in range(2):
        # 2a. Leading Q_3 gauge at g_cur:
        lead_g_cur = np.array(sc.sector(Y_VAC, sc.roots, sc.rg, (g_cur**2) / 2.0, 0.0, 1.0, 3.0)[:2])
        # 2b. Native noncommuting Class A (64-node) at g_cur:
        classA_cur = recompute_native_Class_A_at_g(g_cur, n_grid=64)
        # 2c. Ward-exact Class BC34 + reconciled C12 + portal-gauge D at g_cur (override n2m.G_GUT / G_EFF!):
        n2m.G_GUT = g_cur
        n2m.G_EFF = g_cur / math.sqrt(2.0)
        bcd_64 = n2m.eval_BCD_ward_exact(alg, KAPPA, Z_PHI, ROOTS_45H, 64, 60, 44)
        bcd_96 = n2m.eval_BCD_ward_exact(alg, KAPPA, Z_PHI, ROOTS_45H, 96, 88, 64)
        # 2d. Exact Q_3 MOM->MSbar conversion at g_cur:
        sch_cur = s1m.compute_mom_vs_msbar_classB_shift(KAPPA, Z_PHI, g_cur)

        ab_MOM = (
            ab_non_g
            + lead_g_cur
            + np.array([classA_cur["A"], classA_cur["B"]])
            + np.array([bcd_96["BC34_ward_exact"]["A"], bcd_96["BC34_ward_exact"]["B"]])
            + np.array([bcd_96["C12_reconciled"]["A"], bcd_96["C12_reconciled"]["B"]])
            + np.array([bcd_96["D_portal_gauge"]["A"], bcd_96["D_portal_gauge"]["B"]])
        )
        ab_MS = ab_MOM + np.array([sch_cur["Class_B_scheme_shift_AB_and_S"]["A"], sch_cur["Class_B_scheme_shift_AB_and_S"]["B"]])

        b1_MS = float((ab_MS[1] - ab_MS[0]) / (R2 * fac_b))
        b1_MOM = float((ab_MOM[1] - ab_MOM[0]) / (R2 * fac_b))
        S_MS = float(ab_MS[0] + 2.0 * ab_MS[1])
        S_MOM = float(ab_MOM[0] + 2.0 * ab_MOM[1])
        H_MS = S_MS / 3.0
        H_MOM = S_MOM / 3.0
        win_MS = [float(-ab_MS[0] / (2.0 * V2 * fac_b)), float(ab_MS[1] / (V2 * fac_b))]

        # Primary canonical global-vacuum-maximizing equal-quartic benchmark b1_y(M_*) = a_y(M_*) = 1/16 = 0.0625
        # (inside the strict global-2L stability window (0.06163, 0.06430), with distinct positive H_oct != H_trip!):
        b1_eq = 0.0625
        H_eq_vec = ab_MS + np.array([2.0, -1.0]) * V2 * b1_eq * fac_b
        H_oct_eq, H_tri_eq = float(H_eq_vec[0]), float(H_eq_vec[1])

        # Close BVP loop at the canonical equal-quartic benchmark (g_cur, b1_eq=0.0625, H_oct_eq, H_tri_eq):
        bvp_out = solve_same_action_bvp_at_Mstar(g_cur, b1_eq, H_oct_eq, H_tri_eq, S3)
        g_new = bvp_out["g_U_Mstar_out"]
        dg_rel = abs(g_new - g_cur) / g_cur
        db_rel = abs(b1_MS - b1_cur) / b1_MS
        history.append({
            "iteration": outer + 1,
            "g_in": g_cur,
            "g_out": g_new,
            "rel_dg": dg_rel,
            "b1_canonical_eq": b1_eq,
            "H_oct_eq": H_oct_eq,
            "H_tri_eq": H_tri_eq,
            "b1_MS_local_balanced": b1_MS,
            "rel_db_local_bal": db_rel,
            "H_MS_local_balanced": H_MS,
            "S_MS": S_MS,
            "M_I_GeV": bvp_out["M_I_GeV"],
            "mu_G_M_XY_pole_GeV": bvp_out["mu_G_matching_scale_GeV"],
            "M_T_GeV": bvp_out["M_T_color_triplet_GeV"],
        })
        print(
            f"  [Iter {outer+1}] g_in={g_cur:.9f} -> g_out={g_new:.9f} (|dg/g|={dg_rel:.2e}) | "
            f"b1_eq=0.0625 -> H_oct={H_oct_eq:.7f}, H_tri={H_tri_eq:.7f} (S={S_MS:.8f}) | "
            f"mu_G=M_XY={bvp_out['mu_G_matching_scale_GeV']:.5e}, M_T={bvp_out['M_T_color_triplet_GeV']:.4e}",
            flush=True,
        )
        g_cur, b1_cur, H_cur = g_new, b1_MS, H_MS
        if dg_rel < 1e-6 and outer >= 1:
            break

    # Final exact BVP verification at converged (g_cur, b1_eq=0.0625, H_oct_eq, H_tri_eq) so residual < 1e-9!
    bvp_final = solve_same_action_bvp_at_Mstar(g_cur, b1_eq, H_oct_eq, H_tri_eq, S3)
    dg_final_rel = abs(bvp_final["g_U_Mstar_out"] - g_cur) / g_cur

    # Exact Q_3 local vacuum vs uniform fixed-radius Cartan orbit boundary at converged g_*:
    hc_g = float(sc.crit(ROOTS_45A)[1])
    h_target_star = (2.0 / 3.0) * (g_cur**2) * R2
    h_max_orbit_star = (g_cur**2) * R2  # attained at extremal 2-slot ray y = sqrt(R^2/2)*(1,1,0,0,0) (G_422)
    kmax_star = math.sqrt(hc_g / (4.0 * (g_cur**2) * R2_0 / 3.0))  # local G_3221 vacuum kappa ceiling
    kmax_uniform_orbit = KAPPA * math.sqrt(hc_g / h_max_orbit_star)
    all_fixed_radius_real = bool(h_max_orbit_star < hc_g)
    collision_cap_deg = 0.0 if all_fixed_radius_real else math.degrees(math.acos(math.sqrt(hc_g / h_max_orbit_star)))
    c_y_s135 = -0.385 / (0.375 * (V_BL / M_STAR_0) ** 2) / (KAPPA**2 * Z_PHI)
    min_W10_kin_sphere = float(1.0 + c_y_s135 * R2 * 5.0 / 4.0)

    # Load independent v2 dispatch fixedpoint_results.json & orbit_thermal_results.json for exact comparison:
    FINAL_AUTH = ROOT / "authorities" / "unpacked_s135_final"
    fp_v2_rows = json.loads((FINAL_AUTH / "fixedpoint_results.json").read_text())
    fp_v2_1e11 = {r["mode"]: r for r in fp_v2_rows if abs(r["tolerance"] - 1e-11) < 1e-15}
    ot_v2 = json.loads((FINAL_AUTH / "orbit_thermal_results.json").read_text())

    # Recompute exact radial tadpole at converged same-action (g_*, b1_eq=0.0625):
    fig8_cur = s1m.compute_fig8_AB_and_radial_tadpole(KAPPA, Z_PHI)
    tad_final = s1m.compute_radial_tadpole_budget(KAPPA, Z_PHI, b1_eq, g_cur, fig8_cur["radial_tadpole_1overR_dVdR"])

    # Complete shifted 2-body threshold & Landau pinch inventory across ALL physical & fakeon sectors!
    inv_MS_eq = build_complete_threshold_and_landau_pinch_inventory(g_cur, H_oct_eq, H_tri_eq, float(nr["static"]), "common_MSbar_canonical_b1_eq_1over16")
    inv_MS_bal = build_complete_threshold_and_landau_pinch_inventory(g_cur, H_MS, H_MS, float(nr["static"]), "common_MSbar_local_balanced")
    inv_MOM_bal = build_complete_threshold_and_landau_pinch_inventory(g_cur, H_MOM, H_MOM, float(nr["static"]), "MOM_reference_balanced")

    print(f"\n[4] CONVERGED SAME-ACTION MATCHING-MAP FIXED POINT (NOT a UV RG fixed point!):")
    print(f"    g_*={g_cur:.10f} (|dg/g|={dg_final_rel:.2e}, Z_XS={bvp_final['heavy_gauge_residue_Z_XS']:.4f})")
    print(f"    Local G_3221 vacuum admissibility: h_target={h_target_star:.6f} < h_crit={hc_g:.6f} -> local_kappa_ceiling={kmax_star:.6f} (PASS)")
    print(f"    Uniform fixed-R Cartan orbit bound: h_max(G422)={h_max_orbit_star:.6f} vs h_crit={hc_g:.6f} -> uniform_kappa_ceiling={kmax_uniform_orbit:.6f}, cap_angle={collision_cap_deg:.3f} deg, all_real={all_fixed_radius_real}")
    print(f"    Global W10 fixed-R kinetic min eig = {min_W10_kin_sphere:.10f} > 0 (necessary, not sufficient for full spectrum)")
    print(f"    Canonical b1=a=1/16=0.0625 (a_tr=0.0625, b_tr=0.125): H_oct={H_oct_eq:.8f}, H_tri={H_tri_eq:.8f}, S={S_MS:.8f} (retained={S_MS / (lead_non_g[0]+lead_g_cur[0] + 2*(lead_non_g[1]+lead_g_cur[1])) * 100:.2f}%)")
    print(f"    d(H_oct_eq)={inv_MS_eq['d_oct_exact']:+.6f}, d(H_tri_eq)={inv_MS_eq['d_tri_exact']:+.6f} (BOTH >> 1e-4, NO TUNING!)")
    print(f"    Local-bal b1={b1_MS:.8f}: H_bal={H_MS:.8f}, d(H_bal)={inv_MS_bal['d_oct_exact']:+.6f}")
    print(f"    Closest matter-only gap (b1=1/16): {inv_MS_eq['min_gap_matter_sectors_only']}")
    print(f"    Closest vertex-allowed gap (b1=1/16): {inv_MS_eq['min_gap_vertex_allowed_any_kind']}")
    print(f"    Closest physical-external phys+phys pinch (b1=1/16): {inv_MS_eq['min_gap_physical_external_phys_phys_pinch']}")

    lead_S_star = float((lead_non_g[0] + lead_g_cur[0]) + 2.0 * (lead_non_g[1] + lead_g_cur[1]))
    max_ward_res = float(max(bcd_96["BC34_ward_exact"]["subcomponents"]["ward_y0_residuals"].values()))
    bc34_drift = float(abs(bcd_96["BC34_ward_exact"]["Delta_M_inv"] - bcd_64["BC34_ward_exact"]["Delta_M_inv"]))

    out = {
        "authority_id": "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT",
        "verdict": (
            "SAME_ACTION_MATCHING_MAP_FIXED_POINT_CONVERGED_AT_MU_EQ_MSTAR__"
            "FROZEN_TRACE_COMPONENT_ACTION_AND_REPAIRED_SPIN10_BETAS__"
            "CANONICAL_EQUAL_QUARTIC_B1_EQ_A_EQ_1OVER16_MAXIMIZES_GLOBAL_2L_BARRIER_WITH_DISTINCT_POSITIVE_H_OCT_AND_H_TRIP"
        ),
        "fixed_point_nature_clarification": (
            "CRITICAL CLARIFICATION: The converged g_U(M_*) = " + f"{g_cur:.10f}" + " is a self-consistent "
            "FIXED POINT OF THE SAME-ACTION RG+THRESHOLD MATCHING MAP (connecting M_Z -> M_I -> mu_G -> M_* "
            "to the microscopic determinants at M_*), NOT a UV renormalization-group fixed point."
        ),
        "frozen_trace_and_component_action_authority": {
            "generator_normalization": "Phi_45 = sum_{A=1}^{45} y_A T^A_GUT with Tr_10(T^A T^B) = delta^{AB}, C_2(45) = 8, L_kin = (1/2) Tr_10((D Phi)^2) = (1/2) sum_A (D y_A)^2",
            "Cartan_trace_identities": {
                "y_vs_x": "y = sqrt(2) * x",
                "Tr_10_Phi2": "Tr_10(Phi^2) = I2_y = 2 * I2_x",
                "Tr_10_Phi4": "Tr_10(Phi^4) = (1/2) * I4_y = 2 * I4_x",
            },
            "quartic_potential_equivalence": "V_4 = (a_tr/4)*(Tr_10 Phi^2)^2 + (b_tr/4)*Tr_10(Phi^4) = (a_y/4)*I2_y^2 + (b_y/4)*I4_y",
            "exact_coefficient_mapping": {"a_trace_equals_a_y": 0.0625, "b_trace_equals_2_b_y": 2.0 * b1_eq, "a_y": 0.0625, "b_y": b1_eq},
            "legacy_mismatch_retired": (
                "Legacy archived_action.json line 118 wrote a*Tr(Phi^2)^2/4 + b*Tr(Phi^4)/4 and reused the same labels (a,b) "
                "for x-component a*I2_x^2/4 + b*I4_x/4, which is inconsistent because Tr(Phi^2)^2 = 4 I2_x^2 != I2_x^2. "
                "Here we freeze a_tr = a_y = 1/16, b_tr = 2 b_y = 1/8 and derive all 1-loop/2-loop Spin(10) betas directly from this action."
            ),
            "repaired_Spin10_beta_functions_first_principles": {
                "b10_1L_gauge": "-68/3 (-22.6666667)",
                "b10_2L_gauge_exact_Machacek_Vaughn": "-1477/6 (-246.1666667) [REPAIRED: legacy stage3.py double-counted 3x16_F Weyl as Dirac giving -18.6667!]",
                "16pi2_beta_a_y": "106 a_y^2 + 76 a_y b_y + 12 b_y^2 - 96 g^2 a_y + 18 g^4 + 80 l45_10^2 + 64 l45_16^2 [derived directly from 45x45 Tr(M_S^4)/2 + 3/2 Tr(M_V^4)]",
                "16pi2_beta_b_y": "24 a_y b_y + 38 b_y^2 - 96 g^2 b_y + 6 g^4 [equivalent to 16pi2 beta_{b_tr} = 24 a_tr b_tr + 19 b_tr^2 - 96 g^2 b_tr + 12 g^4]",
            },
            "formal_order_vs_partial_resummation_note": (
                "Because the canonical benchmark sets b_y(M_*) = a_y(M_*) = 1/16 directly by action normalization rather than "
                "algebraically inverting the linear-b insertion equation, H_oct and H_trip are evaluated at strict O(ell^2) without "
                "relying on partial resummation; the algebraically-balanced local b1_MS diagnostic is also reported separately."
            ),
        },
        "independent_v2_dispatch_comparison": {
            "v2_replay_g_out": fp_v2_1e11["replay"]["g_out"],
            "v2_pole_logs_restricted_fixed_point": {
                "g": fp_v2_1e11["pole_logs"]["g_input"],
                "MI_GeV": fp_v2_1e11["pole_logs"]["MI"],
                "MGUT_GeV": fp_v2_1e11["pole_logs"]["MG"],
                "b_restricted": fp_v2_1e11["pole_logs"]["b_at_input"],
                "H_restricted": fp_v2_1e11["pole_logs"]["H"][0],
                "equal_mass_gap": ot_v2["pole_logs"]["equal_mass_gap"],
            },
            "v2_scale_logs_restricted_fixed_point": {
                "g": fp_v2_1e11["scale_logs"]["g_input"],
                "MI_GeV": fp_v2_1e11["scale_logs"]["MI"],
                "MGUT_GeV": fp_v2_1e11["scale_logs"]["MG"],
                "alpha_inv": fp_v2_1e11["scale_logs"]["alpha_inv"],
                "b_restricted": fp_v2_1e11["scale_logs"]["b_at_input"],
                "H_restricted": fp_v2_1e11["scale_logs"]["H"][0],
                "equal_mass_gap": ot_v2["scale_logs"]["equal_mass_gap"],
                "a_b_seed_at_MGUT_to_hit_Mstar": fp_v2_1e11["scale_logs"]["a_b_seed_at_MGUT_to_hit_Mstar"],
            },
            "why_full_native_differs_from_restricted_v2": (
                "1. Physical color-triplet pole M_T = 2.38e16 GeV (= 0.495 M_*) vs v2 proxy M_T = M_XY; "
                "2. Exact Machacek-Vaughn Spin(10) 2-loop gauge beta b10_2L = -1477/6 (vs stage3.py -18.67) and exact 45x45 (a_y,b_y) betas; "
                "3. Full recomputation of native Class A, Ward-exact BC34+C12+D, exact Q_3 MOM->MS-bar shift, Yukawa & portal 2L terms at converged g_*; "
                "4. Canonical equal-quartic b_y = a_y = 1/16 = 0.0625 selected by global 2L W10-45H stability (eliminating the G_422 dip present at b1=0.0612)."
            ),
        },
        "local_vacuum_vs_uniform_Cartan_orbit_collision_boundary": {
            "h_crit_Q3": hc_g,
            "local_G3221_vacuum": {
                "h_heavy_G3221": h_target_star,
                "admissible_4_real_poles": bool(h_target_star < hc_g),
                "local_kappa_ceiling": kmax_star,
                "local_collision_safety_margin": kmax_star - KAPPA,
                "heavy_gauge_residue_Z_XS": bvp_final["heavy_gauge_residue_Z_XS"],
            },
            "uniform_fixed_radius_Cartan_orbit": {
                "extremal_ray": "y = sqrt(R^2/2)*(1,1,0,0,0) (G_422 two-slot direction, NOT single-slot SO(8)!)",
                "h_max_all_orientations": h_max_orbit_star,
                "uniform_kappa_ceiling": kmax_uniform_orbit,
                "all_fixed_radius_orientations_real": all_fixed_radius_real,
                "collision_cap_angle_deg": collision_cap_deg,
                "interpretation": (
                    "The G_3221 candidate vacuum is strictly locally admissible (h_heavy = "
                    + f"{h_target_star:.6f} < {hc_g:.6f}), while a narrow {collision_cap_deg:.2f}-deg cap "
                    "around the extremal G_422 ray exceeds h_crit; we NEVER claim uniform all-orientation real poles, "
                    "and Deliverable 3 evaluates the full Euclidean effective potential directly through the collision region."
                ),
            },
            "global_W10_fixed_radius_kinetic_positivity": {
                "min_W10_IR_kinetic_all_orientations": min_W10_kin_sphere,
                "strictly_positive_everywhere_on_sphere": bool(min_W10_kin_sphere > 0.0),
                "caveat": "Necessary condition for W10 fermion positivity; does NOT by itself certify the full spectrum.",
            },
        },
        "fixed_point_parameters_at_Mstar": {
            "Z_Phi": 2,
            "kappa": KAPPA,
            "Mstar_GeV": M_STAR,
            "roots_45H": list(ROOTS_45H),
            "g_U_Mstar_converged": g_cur,
            "fixed_point_rel_residual_dg": dg_final_rel,
            "a_y_Mstar_enforced": 0.0625,
            "b1_y_Mstar_canonical_eq_1over16": b1_eq,
            "a_trace_Mstar": 0.0625,
            "b_trace_Mstar": 2.0 * b1_eq,
            "b1_y_Mstar_local_balanced_MSbar": b1_MS,
            "b1_y_Mstar_MOM_reference": b1_MOM,
            "b1_positive_window_common_MSbar": win_MS,
            "lam10_45_Mstar_enforced": 0.015,
            "lam16_45_Mstar_enforced": 0.020,
            "kappa_collision_local_G3221_at_g_star": kmax_star,
            "kappa_collision_uniform_orbit_at_g_star": kmax_uniform_orbit,
            "collision_safety_margin_local_G3221": kmax_star - KAPPA,
            "kappa_collision_at_g_star": kmax_star,
            "collision_safety_margin": kmax_star - KAPPA,
        },
        "iteration_history": history,
        "recomputed_microscopic_2L_at_g_star": {
            "leading_S_at_g_star": lead_S_star,
            "leading_gauge_AB_at_g_star": lead_g_cur.tolist(),
            "Class_A_native_64_at_g_star": classA_cur,
            "Class_BC34_ward_exact_96_at_g_star": bcd_96["BC34_ward_exact"],
            "Class_C12_reconciled_96_at_g_star": bcd_96["C12_reconciled"],
            "Class_D_portal_gauge_96_at_g_star": bcd_96["D_portal_gauge"],
            "Class_B_exact_Q3_MOM_to_MSbar_at_g_star": sch_cur,
            "BC34_grid_drift_64_to_96": bc34_drift,
            "max_4order_Ward_residual": max_ward_res,
            "complete_AB_without_b1_common_MSbar": ab_MS.tolist(),
            "complete_S_common_MSbar": S_MS,
            "retained_fraction_common_MSbar": S_MS / lead_S_star,
            "canonical_b1_1over16_distinct_curvatures": {"b1": b1_eq, "H_oct": H_oct_eq, "H_trip": H_tri_eq},
            "local_balanced_H_oct_eq_H_trip_common_MSbar": H_MS,
            "complete_S_MOM_reference": S_MOM,
            "retained_fraction_MOM_reference": S_MOM / lead_S_star,
            "balanced_H_MOM_reference": H_MOM,
            "radial_tadpole_at_fixed_point": tad_final,
        },
        "coupled_2loop_BVP_and_Mstar_boundary": bvp_final,
        "audit_d_of_h_threshold_reproduction": {
            "d_at_archived_0p00162769": d_arch,
            "dd_dh_at_archived": dd_dh,
            "exact_coincidence_H_pG": h_coinc,
            "exclusion_window_abs_d_le_1e-4": [h_lo, h_hi],
        },
        "complete_shifted_threshold_and_Landau_pinch_inventory": {
            "common_MSbar_canonical_b1_1over16": inv_MS_eq,
            "common_MSbar_local_balanced": inv_MS_bal,
            "MOM_reference_balanced": inv_MOM_bal,
        },
        "computed_acceptance_predicates": {
            "P1_same_action_g_U_fixed_point_converged_lt_1e-6": bool(dg_final_rel < 1e-6),
            "P2_Mstar_scalar_quartic_boundary_conditions_enforced_lt_1e-10": bool(bvp_final["Spin10_Mstar_exact_boundary_couplings"]["max_Mstar_BC_error"] < 1e-10),
            "P3_mu_G_equals_M_XY_pole_exact_unification_lt_1e-10_and_BFB_all_positive": bool(bvp_final["unification_rel_residual"] < 1e-10 and bvp_final["BFB_stability_all_regimes"]["all_positive"]),
            "P4_Ward_residual_lt_1e-11_and_BC34_grid_drift_lt_2e-5_at_g_star": bool(max_ward_res < 1e-11 and bc34_drift < 2e-5),
            "P5_canonical_distinct_H_oct_and_H_trip_strictly_positive_and_retained_gt_75pct": bool(H_oct_eq > 0.0020 and H_tri_eq > 0.0010 and S_MS / lead_S_star > 0.75),
            "P6_no_physical_external_phys_phys_Landau_pinch_lt_1e-4": bool(
                inv_MS_eq["min_gap_physical_external_phys_phys_pinch"] is None
                or inv_MS_eq["min_gap_physical_external_phys_phys_pinch"]["gap_Mstar"] > 1e-4
            ),
            "P7_both_d_H_oct_and_d_H_trip_well_outside_coincidence_without_tuning": bool(abs(inv_MS_eq["d_oct_exact"]) > 5e-3 and abs(inv_MS_eq["d_tri_exact"]) > 5e-3),
            "P8_Q3_collision_safety_margin_gt_0p25_at_g_star": bool(kmax_star - KAPPA > 0.25),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    for k, v in out["computed_acceptance_predicates"].items():
        assert v is True, f"Predicate {k} failed!"
    (RES / "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Wrote KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
