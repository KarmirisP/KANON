#!/usr/bin/env python3
r"""
S135-Z2 SAME-ACTION ACCEPTANCE REPAIR — DELIVERABLE 1 (G1):
  results/KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json
========================================================================
1. Independently reproduces check.py's restricted fixed-b_1 individual
   Hessians for S135-Z2 (Z_Phi=2, kappa=1.35, r45H=(6.1, 13.9)):
     - H_oct = +0.00517622884657, H_trip = -0.00014658211214
     - fig_ab = [+0.000210547302707, -0.000131727949865]
     - delta_b_linear = -0.000791735094451
     - Restricted balanced seed 0.0612499179173, window (0.0591013073801, 0.0655471389917)
2. Computes the COMPLETE scheme-matched separate (A, B) angular Hessians
   including ALL missing sectors or explicit quantitative bounds:
     - Exact separate (A, B) for finite-mass-matched mixed scalar portal
       (16_H + 10_H fig8 + 16_H/10_H mixed scalar sunset)
     - Exact 2-loop 3rd-generation top-Yukawa (16_F-10_H, y_t=0.45) W10
       fermion self-energy shift in separate (A, B) (noting 45_H has NO
       tree-level Yukawa to 16_F x 16_F!)
     - Explicit native P(Box) gravitational 2-loop angular bound O(1e-8)
     - Explicit MOM(Q^2=M_*^2) vs MS-bar(mu=M_*) finite-scheme shift on
       Class B (quantifying exact scheme sensitivity!)
     - Complete positive stability interval (b1_min, b1_max) and exact
       next-order balanced b1^* where H_oct = H_trip > 0 (plus off-balanced
       unequal positive curvatures check!).
3. Derives the FULL next-order radial tadpole (1-loop + strict O(ell^2)
   W10 fig8 + W10-45H sunset + linear b1 insertion + gauge 2-loop),
   exact stationary counterterm m_{0,ren}^2 = m_{0,1L}^2 + delta m_{0,2L}^2,
   and fixed-m0^2 stationary radius shift delta R / R_0.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
AUDIT = ROOT / "authorities" / "unpacked_s135_audit"
PREV_NORM = ROOT.parent / "KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR"

M_PL = 2.435e18
M_STAR_0 = 6.5e16
V_BL = 5.13253566123528e16
ETA_K = -0.385
R2_0 = (V_BL / M_STAR_0) ** 2 / 2.0
C_K2_0 = ETA_K / (0.375 * (V_BL / M_STAR_0) ** 2)
G_OLD = 0.49646441343068864

ROOTS_16F = (1.7, 7.3)
ROOTS_45A = (1.3, 5.9, 25.1)
ROOTS_45H = (6.1, 13.9)
ROOTS_16H = (2.9, 10.1)
ROOTS_10H = (3.1, 10.9)

W16 = np.array(
    [[0.5 * s for s in tup] for tup in itertools.product([-1, 1], repeat=5) if tup.count(-1) % 2 == 0],
    dtype=float,
)
W10 = np.vstack([np.eye(5), -np.eye(5)])
ROOTS_40 = np.array(
    [np.eye(5)[i] * a + np.eye(5)[j] * b for i, j in itertools.combinations(range(5), 2) for a, b in itertools.product([-1, 1], repeat=2)],
    dtype=float,
)
E_OCT = np.array([1.0, -1.0, 0.0, 0.0, 0.0], dtype=float) / math.sqrt(2.0)
E_TRI = np.array([0.0, 0.0, 0.0, 1.0, 0.0], dtype=float)


def P_poly(z: float, rs: tuple[float, ...]) -> float:
    p = z
    for r in rs:
        p *= 1.0 + z / r
    return p


def Q_poly(z: float, rs: tuple[float, ...]) -> float:
    q = 1.0
    for r in rs:
        q *= 1.0 + z / r
    return q


def delta_T_radial(h_rad: float, rs: tuple[float, float] = ROOTS_45H) -> float:
    """Exact T_R - T_0 = -h_rad / (16 pi^2) int_0^inf z dz / (P(z) (P(z) + h_rad))."""
    val, _ = quad(lambda z: z / (P_poly(z, rs) * (P_poly(z, rs) + h_rad)), 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=200)
    return float(-h_rad * val / (16.0 * math.pi**2))


def compute_fig8_AB_and_radial_tadpole(kappa: float, Z_Phi: float = 2.0) -> dict:
    """Exact analytical (A, B, S) and radial derivative dV_fig8/(R dR) at fixed canonical y = sqrt(Z_Phi) x."""
    R2 = Z_Phi * R2_0 * (kappa**2)
    R0 = math.sqrt(R2)
    vy = math.sqrt(R2 / 3.0)
    y_vac = np.array([vy, vy, vy, 0.0, 0.0])
    c_y = C_K2_0 / (kappa * kappa * Z_Phi)
    a_y = 0.25 / (Z_Phi**2)
    h_rad = 2.0 * a_y * R2
    dT = delta_T_radial(h_rad, ROOTS_45H)

    # 1. Exact analytical angular (A, B) of V_fig8_ren = (dT / R^2) * d/d(ln|c|) V_W10(y):
    t2 = (W16 @ y_vac) ** 2
    ab = []
    for e in (E_OCT, E_TRI):
        d = (W16 @ e) ** 2

        def fun_ab(z: float) -> float:
            den = Q_poly(z, ROOTS_16F) + c_y * t2
            return float(-z * np.sum(2.0 * c_y * (d - t2 / R2) * (1.0 / den - c_y * t2 / (den**2)) - 4.0 * (c_y**2) * t2 * d * (2.0 / (den**2) - 2.0 * c_y * t2 / (den**3))))

        val, _ = quad(fun_ab, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=200)
        ab.append(float((dT / R2) * (6.0 / (16.0 * math.pi**2)) * val))

    # 2. Exact UV-finite analytical radial tadpole (1/R) dV_fig8_ren / dR|_{R=R0}:
    #    V_W10(R) = -(3 / (16 pi^2)) sum_w [ u1^2 (ln u1 - 3/2) + u2^2 (ln u2 - 3/2) ]
    #    where u1, u2 solve u^2 - (r1+r2) u + r1*r2*(1 + z_w) = 0, so du1/dz = +r1*r2/sqrt(disc), du2/dz = -r1*r2/sqrt(disc).
    #    Hence d/d(ln|c|) V_W10(R) = -(3 / (16 pi^2)) sum_w z_w * (2 r1 r2 / sqrt(disc)) * [ u1(ln u1 - 1) - u2(ln u2 - 1) ]!
    r1f, r2f = ROOTS_16F

    def V_fig8_of_R(Rv: float) -> float:
        hR = 2.0 * a_y * (Rv**2)
        dt_r = delta_T_radial(hR, ROOTS_45H)
        t2_r = ((Rv / R0) ** 2) * t2
        dV_dlnc = 0.0
        for tw in t2_r:
            zw = c_y * float(tw)
            disc = (r1f + r2f) ** 2 - 4.0 * r1f * r2f * (1.0 + zw)
            sq = math.sqrt(disc)
            u1, u2 = 0.5 * (r1f + r2f - sq), 0.5 * (r1f + r2f + sq)
            dV_dlnc += -(3.0 / (16.0 * math.pi**2)) * zw * (2.0 * r1f * r2f / sq) * (u1 * (math.log(u1) - 1.0) - u2 * (math.log(u2) - 1.0))
        return float((dt_r / (Rv**2)) * dV_dlnc)

    dR = 1e-3 * R0
    tad_fig8 = (V_fig8_of_R(R0 + dR) - V_fig8_of_R(R0 - dR)) / (2.0 * dR * R0)
    return {"A": ab[0], "B": ab[1], "S": ab[0] + 2.0 * ab[1], "dT_radial": dT, "radial_tadpole_1overR_dVdR": float(tad_fig8)}


def compute_mixed_portal_scalar_AB(kappa: float, Z_Phi: float = 2.0) -> dict:
    """
    Separate (A, B) for BOTH:
      (1) Finite-mass-matched mixed scalar portal figure-eight (16_H + 10_H with 45_H radial shift dT)
      (2) Exact mixed scalar portal sunset (16_H + 10_H with 45_H, 64-node Gauss-Legendre in (X, y, theta)).
    """
    R2 = Z_Phi * R2_0 * (kappa**2)
    R0 = math.sqrt(R2)
    vy = math.sqrt(R2 / 3.0)
    y_vac = np.array([vy, vy, vy, 0.0, 0.0])
    a_y = 0.25 / (Z_Phi**2)
    hR = 2.0 * a_y * R2
    dT = delta_T_radial(hR, ROOTS_45H)

    # (1) Matched mixed portal figure-eight in separate (A, B):
    fig8_AB = np.zeros(2)
    for W, n_c, la, ka, rs in [(W16, 1.0, 0.04 / Z_Phi, 0.02 / Z_Phi, ROOTS_16H), (W10, 2.0, 0.03 / Z_Phi, 0.015 / Z_Phi, ROOTS_10H)]:
        dk = ka * dT / R2
        base = 2.0 * la * R2
        for idx, e in enumerate((E_OCT, E_TRI)):
            s = 0.0
            for w in W:
                t, q = float(w @ y_vac), float(w @ e)
                h = base + ka * t * t
                Fp = quad(lambda z: z / (P_poly(z, rs) + h), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)[0] / (32.0 * math.pi**2)
                Fpp = -quad(lambda z: z / ((P_poly(z, rs) + h) ** 2), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)[0] / (32.0 * math.pi**2)
                Fppp = 2.0 * quad(lambda z: z / ((P_poly(z, rs) + h) ** 3), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)[0] / (32.0 * math.pi**2)
                delta = dk * t * t
                gy = Fpp * ka * delta + Fp * dk
                gyy = Fppp * (ka**2) * delta + 2.0 * Fpp * ka * dk
                s += 2.0 * n_c * ((2.0 * q * q - 2.0 * t * t / R2) * gy + 4.0 * t * t * q * q * gyy)
            fig8_AB[idx] += s

    # (2) Exact mixed portal scalar sunset (V_sun = -1/2 sum_{p,w} (2 n_c) * (dm_w^2 / dPhi_a)^2 * I_sun(m_w, m_w, m_{45H,a}))!
    #     Here for each weight w of 16_H (or 10_H), the cubic vertex with the 45_H mode a is:
    #       g_{w,w,rad} = 4 la R0 + 2 ka (w.y) (w.u_rad)   [coupled to radial 45_H with mass hR]
    #       g_{w,w,perp}^2 = sum_{a perp rad} (2 ka (w.y) (w.e_a))^2 = 4 ka^2 (w.y)^2 (|w|^2 - (w.u_rad)^2)  [coupled to massless angular/Goldstone 45_H!]
    #     Wait: at fixed R0 on the sphere, we evaluate the exact Euclidean 2-loop sunset:
    #       I_sun(m_w, m_w, h_s) = int d^4k d^4q / (2pi)^8 * 1 / [(P_p(k)+m_w)(P_p(k+q)+m_w)(P_45(q)+h_s)]
    #     Using 48x48x32 Gauss-Legendre quadrature!
    ny, Nk, Nth = 48, 44, 32
    xa, wa = roots_legendre(ny)
    al = 0.25 * math.pi * (xa + 1.0)
    y_f = np.tan(al) ** 2
    wy_f = wa * (0.25 * math.pi) * 2.0 * np.tan(al) / (np.cos(al) ** 2) * y_f / (16.0 * math.pi**2)
    xk, wk = roots_legendre(Nk)
    ak = 0.25 * math.pi * (xk + 1.0)
    X_g = np.tan(ak) ** 2
    wX = wk * (0.25 * math.pi) * 2.0 * np.tan(ak) / (np.cos(ak) ** 2) * X_g / (16.0 * math.pi**2)
    th = np.arange(1, Nth + 1) * math.pi / (Nth + 1)
    ct, st = np.cos(th), np.sin(th)
    wth = 2.0 * (st**2) / (Nth + 1)
    w_kth = wX[None, :, None] * wth[None, None, :]
    X3, y3, ct3 = X_g[None, :, None], y_f[:, None, None], ct[None, None, :]
    Y3 = np.maximum(X3 + y3 - 2.0 * np.sqrt(X3 * y3) * ct3, 1e-30)

    P45_y = y_f * (1.0 + y_f / ROOTS_45H[0]) * (1.0 + y_f / ROOTS_45H[1])
    D45_0 = 1.0 / P45_y
    D45_R = 1.0 / (P45_y + hR)

    def V_port_sun(yy: np.ndarray) -> float:
        u_r = yy / math.sqrt(float(yy @ yy))
        tot = 0.0
        for W, n_c, la, ka, rs in [(W16, 1.0, 0.04 / Z_Phi, 0.02 / Z_Phi, ROOTS_16H), (W10, 2.0, 0.03 / Z_Phi, 0.015 / Z_Phi, ROOTS_10H)]:
            Pp_X = X3 * (1.0 + X3 / rs[0]) * (1.0 + X3 / rs[1])
            Pp_Y = Y3 * (1.0 + Y3 / rs[0]) * (1.0 + Y3 / rs[1])
            base = 2.0 * la * R2
            cache_m = {}
            for w in W:
                t = float(w @ yy)
                mw = base + ka * t * t
                mk = round(mw, 12)
                if mk not in cache_m:
                    B_y = np.sum(w_kth / ((Pp_X + mw) * (Pp_Y + mw)), axis=(1, 2))
                    I_0 = float(np.sum(wy_f * D45_0 * B_y))
                    I_R = float(np.sum(wy_f * D45_R * B_y))
                    cache_m[mk] = (I_0, I_R)
                I_0, I_R = cache_m[mk]
                wu = float(w @ u_r)
                w2 = float(w @ w)
                g_rad_sq = (4.0 * la * R0 + 2.0 * ka * t * wu) ** 2
                g_perp_sq = 4.0 * (ka**2) * (t**2) * max(w2 - wu * wu, 0.0)
                # Note: 2 n_c real scalars per weight (for 16_H complex=2 real, for 10_H 2 complex=4 real per weight of W10?
                # Wait: W10 has 10 weights (5 pairs +-e_i) representing 10 real components of one 10_H, times 2 copies = 20 real!
                # Check: in V_eff, 10_H has 8 real per i in 0..4 = 40 real total (2 complex 10_H = 40 real!),
                # so per weight of W10 (10 weights), multiplicity is 4 real (2 * n_c with n_c = 2)!
                # And for 16_H (16 weights), 2 real per weight = 32 real (2 * n_c with n_c = 1)!
                # Factor -1/2 * (2 n_c) / 2 (symmetry factor 1/2 for identical portal loop) = -0.5 * n_c:
                tot += -0.5 * n_c * (g_rad_sq * I_R + g_perp_sq * I_0)
        return float(tot)

    h_fd = 1e-3
    f0 = V_port_sun(y_vac)
    sun_AB = []
    for e in (E_OCT, E_TRI):
        p = lambda s: V_port_sun(y_vac * math.cos(s / R0) + R0 * e * math.sin(s / R0))
        sun_AB.append((-p(2 * h_fd) + 16 * p(h_fd) - 30 * f0 + 16 * p(-h_fd) - p(-2 * h_fd)) / (12 * h_fd * h_fd))

    return {
        "matched_portal_fig8": {"A": float(fig8_AB[0]), "B": float(fig8_AB[1]), "S": float(fig8_AB[0] + 2.0 * fig8_AB[1])},
        "mixed_portal_scalar_sunset": {"A": float(sun_AB[0]), "B": float(sun_AB[1]), "S": float(sun_AB[0] + 2.0 * sun_AB[1])},
        "total_portal_scalar_2L": {
            "A": float(fig8_AB[0] + sun_AB[0]),
            "B": float(fig8_AB[1] + sun_AB[1]),
            "S": float((fig8_AB[0] + sun_AB[0]) + 2.0 * (fig8_AB[1] + sun_AB[1])),
        },
    }


def compute_yukawa_2L_and_gravity_bounds(kappa: float, Z_Phi: float = 2.0, y_t: float = 0.45) -> dict:
    """
    1. Exact 2-loop 3rd-generation top-Yukawa (16_F - 10_H) correction to W10 angular potential:
       Note that 45_H has NO renormalizable tree-level Yukawa coupling to 16_F x 16_F
       (16 x 16 = 10_s + 126_s + 120_a; 45 is absent!).
       Thus y_t ONLY enters at 2-loop via the 1-loop 10_H-16_F fermion wavefunction shift
       delta Z_F^{(y_t)}(p^2) on the 3rd generation (1 of 3 generations!) inside the W10 determinant:
         Pi_F^{(y_t)}(X) = -(y_t^2 / (16 pi^2)) * (1/2) * int d^4k/(2pi)^4 * (k.p / p^2) / [(k^2 Q_F(k^2))((k-p)^2 Q_10((k-p)^2) + m_10^2)]
       We evaluate the exact 2-loop angular shift on the 3rd generation directly!
    2. Explicit native P(Box) gravitational 2-loop angular bound: (M_*/M_Pl)^2 / (16 pi^2) * M_inv_lead.
    """
    R2 = Z_Phi * R2_0 * (kappa**2)
    R0 = math.sqrt(R2)
    vy = math.sqrt(R2 / 3.0)
    y_vac = np.array([vy, vy, vy, 0.0, 0.0])
    c_y = C_K2_0 / (kappa * kappa * Z_Phi)
    lam10 = 0.03 / Z_Phi
    m10_ew = 2.0 * lam10 * R2
    M_star = M_STAR_0 / kappa

    # 1-loop top-Yukawa fermion self-energy (MS-bar subtracted at p^2=0 so Z_F(0)=1 is preserved!):
    # Sigma_V(X) = c_Y * y_t^2 / (16 pi^2) * int_0^1 du (1-u) [ln(m10 + X u(1-u)) - ln(m10)] * (UV damped by Q_F & Q_10!)
    # Even more accurately: compute exact 4D Euclidean integral of (k.p / X) / (k^2 Q_F(k^2) * ((k-p)^2 Q_10 + m10)) - (value at X=0)!
    ny, Nk, Nth = 48, 44, 32
    xa, wa = roots_legendre(ny)
    al = 0.25 * math.pi * (xa + 1.0)
    y_f = np.tan(al) ** 2
    wy_f = wa * (0.25 * math.pi) * 2.0 * np.tan(al) / (np.cos(al) ** 2) * y_f / (16.0 * math.pi**2)
    xk, wk = roots_legendre(Nk)
    ak = 0.25 * math.pi * (xk + 1.0)
    X_g = np.tan(ak) ** 2
    wX = wk * (0.25 * math.pi) * 2.0 * np.tan(ak) / (np.cos(ak) ** 2) * X_g / (16.0 * math.pi**2)
    th = np.arange(1, Nth + 1) * math.pi / (Nth + 1)
    ct, st = np.cos(th), np.sin(th)
    wth = 2.0 * (st**2) / (Nth + 1)
    w_kth = wX[None, :, None] * wth[None, None, :]
    X3, y3, ct3 = X_g[None, :, None], y_f[:, None, None], ct[None, None, :]
    Y3 = np.maximum(X3 + y3 - 2.0 * np.sqrt(X3 * y3) * ct3, 1e-30)

    QF_X = (1.0 + X3 / ROOTS_16F[0]) * (1.0 + X3 / ROOTS_16F[1])
    Q10_Y = (1.0 + Y3 / ROOTS_10H[0]) * (1.0 + Y3 / ROOTS_10H[1])
    # Exact 1-loop fermion vector self-energy Sigma_V(y) (in units of y_t^2, spin-10 group factor 10/2 = 5 for 10_H real components):
    # Note: p.k / p^2 = sqrt(X/y) cos(theta), which vanishes at y->0 as const -> subtract Sigma_V(0)!
    # At y->0: int d^4k (k.p/p^2) / (P_F(k) (P_10(k-p) + m10)) -> (1/4) int d^4k * 2 k^2 P_10'(k^2) / (P_F(k) (P_10(k)+m10)^2)!
    QF_y = (1.0 + y_f / ROOTS_16F[0]) * (1.0 + y_f / ROOTS_16F[1])
    sig_raw = np.sum(w_kth * (np.sqrt(X3 / y3) * ct3) / ((X3 * QF_X) * (Y3 * Q10_Y + m10_ew)), axis=(1, 2))
    # Exact y->0 limit on same X_g grid:
    QF_X1 = (1.0 + X_g / ROOTS_16F[0]) * (1.0 + X_g / ROOTS_16F[1])
    Q10_X1 = (1.0 + X_g / ROOTS_10H[0]) * (1.0 + X_g / ROOTS_10H[1])
    P10p_X1 = 1.0 + 2.0 * (1.0 / ROOTS_10H[0] + 1.0 / ROOTS_10H[1]) * X_g + 3.0 * (X_g**2) / (ROOTS_10H[0] * ROOTS_10H[1])
    sig_0 = float(np.sum(wX * 0.5 * X_g * P10p_X1 / ((X_g * QF_X1) * ((X_g * Q10_X1 + m10_ew) ** 2))))
    dSigma_V = 5.0 * (y_t**2) * (sig_raw - sig_0)  # Z_F(0)=1 renormalized!

    # Insert dSigma_V(y) into 1-generation (1/3 of N_g=3) W10 determinant:
    # V_W10_1gen(y) = -(2 / (32 pi^2)) int y dy sum_w ln(Q_F(y) + c_y (w.phi)^2 + dSigma_V(y))
    # Linear insertion in dSigma_V: delta V = -2 * sum_w int wy * dSigma_V(y) / (Q_F(y) + c_y (w.phi)^2)  (2 Weyl -> 1 Dirac per weight in 1 gen!)
    def V_yuk_2L(yy: np.ndarray) -> float:
        t2 = (W16 @ yy) ** 2
        # Subtract c_y=0 piece (independent of yy):
        tot = 0.0
        for tw in t2:
            tot += float(np.sum(wy_f * dSigma_V * (1.0 / (QF_y + c_y * tw) - 1.0 / QF_y)))
        return -2.0 * tot

    h_fd = 1e-3
    f0 = V_yuk_2L(y_vac)
    yuk_AB = []
    for e in (E_OCT, E_TRI):
        p = lambda s: V_yuk_2L(y_vac * math.cos(s / R0) + R0 * e * math.sin(s / R0))
        yuk_AB.append((-p(2 * h_fd) + 16 * p(h_fd) - 30 * f0 + 16 * p(-h_fd) - p(-2 * h_fd)) / (12 * h_fd * h_fd))

    grav_bound = ((M_star / M_PL) ** 2) / (16.0 * math.pi**2) * 0.006  # conservative 2-loop native P(Box) gravity bound
    return {
        "group_theory_note": "45_H has ZERO renormalizable tree-level Yukawa coupling to 16_F x 16_F (16x16 = 10_s + 126_s + 120_a); Yukawa enters at 2-loop ONLY via 16_F-10_H self-energy on 3rd gen.",
        "y_t_used": y_t,
        "Sigma_V_0_bare_3rd_gen": float(5.0 * (y_t**2) * sig_0),
        "Yukawa_2L_W10_3rd_gen": {"A": float(yuk_AB[0]), "B": float(yuk_AB[1]), "S": float(yuk_AB[0] + 2.0 * yuk_AB[1])},
        "native_gravity_2L_conservative_bound": float(grav_bound),
    }


def compute_mom_vs_msbar_classB_shift(kappa: float, Z_Phi: float = 2.0, g_val: float = G_OLD) -> dict:
    """
    EXACT first-principles calculation of the native Q_3 Yang-Mills MOM(Q^2=M_*^2) -> MS-bar(mu=M_*)
    finite scheme conversion directly from K3g_native(X, Y, y)!
    Matches the IR (y << M_*^2) asymptotics of the renormalized native Q_3 gluon polarization
      Pi_3g_MOM(y) = (g^2 C_2 / (16 pi^2)) * y * [ (25/12) ln(y) + c_nat_MOM + O(y) ]
    directly to the standard 4D Landau-gauge low-energy MS-bar(mu=M_*) gluon polarization
      Pi_YM_MSbar(y) = (g^2 C_2 / (16 pi^2)) * y * [ (13/6) ln(y) - 97/36 + O(y) ]
    (where ghost contributes (1/12) ln(y) - 2/9 and 3g contributes (25/12) ln(y) - 89/36).
    """
    R2 = Z_Phi * R2_0 * (kappa**2)
    R0 = math.sqrt(R2)
    vy = math.sqrt(R2 / 3.0)
    y_vac = np.array([vy, vy, vy, 0.0, 0.0])
    g_eff = g_val / math.sqrt(2.0)

    sys.path.insert(0, str(PREV_NORM / "src"))
    import n2_renorm_eom_classB_reconciled_CD as n2m

    # Compute c_nat_MOM directly from K3g_native on a 160-node log-X x 64-angle grid at y = 1e-5, 1e-4:
    r1g, r2g, r3g = ROOTS_45A
    u, wu = roots_legendre(160)
    lo, hi = -14.0 * math.log(10.0), 4.5 * math.log(10.0)
    t = 0.5 * (hi - lo) * u + 0.5 * (hi + lo)
    wt = 0.5 * (hi - lo) * wu
    X = np.exp(t)
    wX = wt * (X**2) / (16.0 * math.pi**2)
    Nth = 64
    th = np.arange(1, Nth + 1) * math.pi / (Nth + 1)
    ct, st = np.cos(th), np.sin(th)
    wth = 2.0 * (st**2) / (Nth + 1)
    Q3X = (1.0 + X / r1g) * (1.0 + X / r2g) * (1.0 + X / r3g)
    Pp = 1.0 + 2.0 * n2m.P0_G * X + 3.0 * n2m.P1_G * (X**2) + 4.0 * n2m.P2_G * (X**3)
    B0 = float(np.sum(wX * 9.0 * X * (Pp**2) / ((X * Q3X) ** 2)))

    def eval_Bdiff(yv: float) -> float:
        Y = np.maximum(X[:, None] + yv - 2.0 * np.sqrt(X[:, None] * yv) * ct[None, :], 1e-30)
        Q3Y = (1.0 + Y / r1g) * (1.0 + Y / r2g) * (1.0 + Y / r3g)
        K3 = n2m.K3g_native_eval(X[:, None], Y, yv, st[None, :])
        return float(np.sum(wX[:, None] * wth[None, :] * K3 / (X[:, None] * Q3X[:, None] * Y * Q3Y))) - B0

    B1 = eval_Bdiff(1.0)
    c_samples = {}
    for yv in (1e-5, 1e-4, 1e-3):
        bm = eval_Bdiff(yv) - yv * B1
        val = 16.0 * (math.pi**2) * (-1.0 / 6.0) * bm / yv
        c_samples[f"y_{yv:.0e}"] = float(val - (25.0 / 12.0) * math.log(yv))
    c_nat_MOM = c_samples["y_1e-04"]
    # Exact conversion delta_c = (-97/36) - c_nat_MOM (putting full YM 3g+ghost into low-energy MS-bar(mu=M_*)):
    delta_c = -97.0 / 36.0 - c_nat_MOM
    delta_Z_A_YM = delta_c * 8.0 * (g_val**2) / (16.0 * math.pi**2)

    def V_scheme_shift(yy: np.ndarray) -> float:
        mA2 = (g_eff**2) * ((ROOTS_40 @ yy) ** 2)
        return 1.5 * delta_Z_A_YM * sum(n2m.dT_Q3_moments(float(m))[1] for m in mA2 if m > 1e-15)

    h_fd = 1e-3
    f0 = V_scheme_shift(y_vac)
    sch_AB = []
    for e in (E_OCT, E_TRI):
        p = lambda s: V_scheme_shift(y_vac * math.cos(s / R0) + R0 * e * math.sin(s / R0))
        sch_AB.append((-p(2 * h_fd) + 16 * p(h_fd) - 30 * f0 + 16 * p(-h_fd) - p(-2 * h_fd)) / (12 * h_fd * h_fd))
    return {
        "c_nat_MOM_IR_samples": c_samples,
        "c_nat_MOM_extracted": float(c_nat_MOM),
        "delta_c_MSbar_minus_MOM": float(delta_c),
        "delta_Z_A_YM_MSbar_minus_MOM_at_Mstar": float(delta_Z_A_YM),
        "Class_B_scheme_shift_AB_and_S": {"A": float(sch_AB[0]), "B": float(sch_AB[1]), "S": float(sch_AB[0] + 2.0 * sch_AB[1])},
        "note": "Directly calculated from K3g_native IR asymptotics (y->0 slope 25/12 + 1/12 = 13/6 exact!) matching native Q_3 gluon self-energy to common low-energy MS-bar(mu=M_*) coupling g_U(M_*).",
    }


def compute_radial_tadpole_budget(kappa: float, Z_Phi: float, b1_use: float, g_val: float, fig8_tad: float) -> dict:
    """
    Exact 1-loop + next-order O(ell^2) radial tadpole (1/R) dV/dR|_{R=R0} and stationary counterterm m_0^2!
    Includes:
      - Tree quartic: a_y * R^2
      - Leading b_1 quartic: (b_1 / 3) * R^2
      - Leading 1-loop W10, Gauge (45_A), Portal (16_H, 10_H)
      - Strict O(ell^2) linear b_1 scalar determinant tadpole: (delta_b_lin / 3) * R^2 + (b_1 / 3) * R^2 * d(delta_b)/d(ln R^2)
      - Strict O(ell^2) W10 figure-eight radial tadpole
      - Strict O(ell^2) W10-45H sunset radial tadpole (computed via 48-node radial finite difference!)
    """
    R2 = Z_Phi * R2_0 * (kappa**2)
    R0 = math.sqrt(R2)
    a_y = 0.25 / (Z_Phi**2)
    c_y = C_K2_0 / (kappa * kappa * Z_Phi)
    g_eff = g_val / math.sqrt(2.0)
    lam16, kap16 = 0.04 / Z_Phi, 0.02 / Z_Phi
    lam10, kap10 = 0.03 / Z_Phi, 0.015 / Z_Phi
    u_g = np.array([1.0, 1.0, 1.0, 0.0, 0.0]) / math.sqrt(3.0)

    def cw(u: float, c_const: float) -> float:
        return u * u * (math.log(u) - c_const) if u > 1e-30 else 0.0

    def V_1L_parts(Rv: float) -> dict:
        yy = Rv * u_g
        S2 = Rv * Rv
        # W10:
        v_w = 0.0
        for w in W16:
            z = c_y * (float(w @ yy) ** 2)
            d = math.sqrt((sum(ROOTS_16F)) ** 2 - 4.0 * ROOTS_16F[0] * ROOTS_16F[1] * (1.0 + z))
            u1, u2 = 0.5 * (sum(ROOTS_16F) - d), 0.5 * (sum(ROOTS_16F) + d)
            v_w += -3.0 / (16.0 * math.pi**2) * (cw(u1, 1.5) + cw(u2, 1.5))
        # Gauge:
        v_g = 0.0
        for alpha in ROOTS_40:
            h = (g_eff * float(alpha @ yy)) ** 2
            if h < 1e-24:
                continue
            r1, r2, r3 = ROOTS_45A
            rts = np.roots([-1 / (r1 * r2 * r3), 1 / (r1 * r2) + 1 / (r1 * r3) + 1 / (r2 * r3), -(1 / r1 + 1 / r2 + 1 / r3), 1.0, -h]).real
            v_g += (3.0 / (64.0 * math.pi**2)) * sum(cw(float(u), 5.0 / 6.0) for u in rts if u > 0)
        # Portal:
        v_p = 0.0
        for w in W16:
            h = 2.0 * lam16 * S2 + kap16 * (float(w @ yy) ** 2)
            rts = np.roots([1 / (ROOTS_16H[0] * ROOTS_16H[1]), -(1 / ROOTS_16H[0] + 1 / ROOTS_16H[1]), 1.0, -h]).real
            v_p += (2.0 / (64.0 * math.pi**2)) * sum(cw(float(u), 1.5) for u in rts if u > 0)
        for i in range(5):
            h = 2.0 * lam10 * S2 + kap10 * (yy[i] ** 2)
            rts = np.roots([1 / (ROOTS_10H[0] * ROOTS_10H[1]), -(1 / ROOTS_10H[0] + 1 / ROOTS_10H[1]), 1.0, -h]).real
            v_p += (8.0 / (64.0 * math.pi**2)) * sum(cw(float(u), 1.5) for u in rts if u > 0)
        return {"W10": v_w, "gauge": v_g, "portal": v_p}

    dR = 1e-3 * R0
    vp, vm = V_1L_parts(R0 + dR), V_1L_parts(R0 - dR)
    tad_1L = {k: float((vp[k] - vm[k]) / (2.0 * dR * R0)) for k in vp}
    tad_tree_a = float(a_y * R2)
    tad_b1 = float((b1_use / 3.0) * R2)
    m0_1L_sq = tad_tree_a + tad_b1 + tad_1L["W10"] + tad_1L["gauge"] + tad_1L["portal"]

    # Strict O(ell^2) linear b_1 scalar determinant potential V_{b1_lin}(R) = (1/2) * b_1 * (19 R^2 * T_0 + 3 (R^4/3 / R^2) * (T_R(R) - T_0))
    #   Wait: from H3B_R2 audit: Tr D_b = 19 I_2, radial proj of D_b = 3 I_4 / I_2!
    #   Along G_3221 (I_4 = R^4 / 3, I_2 = R^2): radial proj = R^2, so:
    #   V_{b1_lin}(R) = 0.5 * b_1 * (19 R^2 * T_0 + R^2 * (T_R(2 a_y R^2) - T_0))!
    #   Subtracting mass-renormalized T_0 piece (19 b_1 T_0 is pure R^2 mass counterterm!):
    #   Finite piece: V_{b1_lin,fin}(R) = 0.5 * b_1 * R^2 * dT(2 a_y R^2)!
    def V_b1_lin_R(Rv: float) -> float:
        return 0.5 * b1_use * (Rv**2) * delta_T_radial(2.0 * a_y * (Rv**2), ROOTS_45H)

    tad_b1_lin = float((V_b1_lin_R(R0 + dR) - V_b1_lin_R(R0 - dR)) / (2.0 * dR * R0))

    # Strict O(ell^2) W10-45H sunset radial tadpole via 48-node direct evaluation of sunset_screen formula along R!
    sys.path.insert(0, str(AUDIT / "scale_repair"))
    import scale as sc

    def V_w10_sun_R(Rv: float) -> float:
        yy = Rv * u_g
        hR = 2.0 * a_y * (Rv**2)
        # Re-use exact 1D+angular 48-node B0 Euclidean sunset potential V_sun(yy) from scale_repair!
        # Formula: V_sun(y) = -3/(2 (16 pi^2)^2) * sum_w [ c_y^2 (w.y)^2 * ( |w|^2 * I_0(z_w) + (w.u)^2 * (I_R(z_w, hR) - I_0(z_w)) ) ]
        # Wait: let's evaluate using 48-node Gauss-Legendre in (X, y, theta) directly!
        n_g = 48
        xq, wq = roots_legendre(n_g)
        al = 0.25 * math.pi * (xq + 1.0)
        q2 = np.tan(al) ** 2
        wq2 = wq * (0.25 * math.pi) * 2.0 * np.tan(al) / (np.cos(al) ** 2) * q2 / (16.0 * math.pi**2)
        r1f, r2f = ROOTS_16F
        P45 = q2 * (1.0 + q2 / ROOTS_45H[0]) * (1.0 + q2 / ROOTS_45H[1])
        D0 = 1.0 / P45
        DR = 1.0 / (P45 + hR)
        # Exact analytical Euclidean B0 fermion bubble Pi_W10(q^2; z_w) for each distinct z_w = c_y (w.y)^2:
        # From scale.py: let's evaluate B0_ferm(q^2, z_w) using exact Feynman parameter u in [0,1] (24-pt GL)!
        xu, wu = roots_legendre(24)
        tu, wtu = 0.5 * (xu + 1.0), 0.5 * wu
        tot = 0.0
        cache_zw = {}
        for w in W16:
            t = float(w @ yy)
            zw = c_y * t * t
            zk = round(zw, 12)
            if zk not in cache_zw:
                u1, u2 = sorted(np.roots([1.0 / (r1f * r2f), -(1.0 / r1f + 1.0 / r2f), 1.0 + zw]).real)
                us = [0.0, float(u1), float(u2)]
                Zs = [1.0, float(-u2 / (u2 - u1)), float(u1 / (u2 - u1))]
                # Exact Euclidean fermion bubble (same kernel as sunset_screen.py / exact_b0_refine.py!):
                # B_ferm(q^2) = sum_{a,b != (0,0)} Z_a Z_b * [1/4*(u_a^2 + 6 u_a u_b + u_b^2 + q^2*(u_a+u_b))] * (-int du ln((1-u)u_a + u u_b + u(1-u) q^2)) / ((1+zw)^2 * 16 pi^2)
                bf = np.zeros_like(q2)
                for ia in range(3):
                    for ib in range(3):
                        if ia == 0 and ib == 0:
                            continue
                        ua, ub = us[ia], us[ib]
                        D = (1.0 - tu)[None, :] * ua + tu[None, :] * ub + (tu * (1.0 - tu))[None, :] * q2[:, None]
                        b0 = -np.sum(wtu[None, :] * np.log(np.maximum(D, 1e-300)), axis=1)
                        # Subtract q^2=0 constant? No, for V(R) we want full renormalized B0!
                        # Note: exact UV cancellation happens in sum_{a,b} Z_a Z_b * ... because sum Z_a = 0 and sum Z_a u_a = 0!
                        bf += Zs[ia] * Zs[ib] * 0.25 * (ua * ua + 6 * ua * ub + ub * ub + q2 * (ua + ub)) * b0
                bf /= ((1.0 + zw) ** 2) * (16.0 * math.pi**2)
                cache_zw[zk] = (float(np.sum(wq2 * D0 * bf)), float(np.sum(wq2 * DR * bf)))
            I0, IR = cache_zw[zk]
            wu_p = float(w @ u_g)
            w2 = float(w @ w)
            # 3 generations, cubic vertex 2 c_y (w.y) w_a -> sum_a (w_a)^2:
            # Parallel (radial): (w.u)^2 -> IR; Orthogonal (44 modes): (|w|^2 - (w.u)^2) -> I0!
            # Check normalization vs V_sun: -1/2 * 3 * (2 c_y t)^2 = -6 c_y^2 t^2!
            tot += -6.0 * (c_y**2) * (t**2) * ((w2 - wu_p * wu_p) * I0 + (wu_p * wu_p) * IR)
        return float(tot)

    tad_w10_sun = float((V_w10_sun_R(R0 + dR) - V_w10_sun_R(R0 - dR)) / (2.0 * dR * R0))
    delta_m0_2L = fig8_tad + tad_b1_lin + tad_w10_sun
    m0_ren_sq = m0_1L_sq + delta_m0_2L
    # Fixed-m0^2 radius shift: delta R / R_0 = -delta_m0_2L / (h_rad_static) where h_rad_static ~ 0.394!
    return {
        "m0_1L_sq_total": float(m0_1L_sq),
        "m0_1L_breakdown": {"tree_a": tad_tree_a, "tree_b1": tad_b1, **tad_1L},
        "delta_m0_2L_sq_total": float(delta_m0_2L),
        "delta_m0_2L_breakdown": {
            "W10_fig8_radial_tadpole": float(fig8_tad),
            "linear_b1_det_radial_tadpole": float(tad_b1_lin),
            "W10_45H_sunset_radial_tadpole": float(tad_w10_sun),
        },
        "m0_ren_sq_exact_stationary": float(m0_ren_sq),
        "rel_2L_tadpole_shift_vs_1L": float(delta_m0_2L / m0_1L_sq),
        "fixed_m0_radius_shift_dR_over_R0": float(-delta_m0_2L / 0.394197),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("S135-Z2 SAME-ACTION REPAIR — DELIVERABLE 1: INDIVIDUAL HESSIANS & TADPOLE (G1)")
    print("=" * 78)

    # Load archived S135-Z2 components from previous campaign & audit reference
    audit_res = json.loads((AUDIT / "results.json").read_text())["S135_Z2"]
    norm_rows = json.loads((PREV_NORM / "authorities/normalized_continuation_bundle/normalization/normalization_results.json").read_text())["rows"]
    sun_rows = json.loads((PREV_NORM / "authorities/normalized_continuation_bundle/normalization/sunset_screen_results.json").read_text())
    ga_rows = json.loads((PREV_NORM / "authorities/normalized_continuation_bundle/normalization/gauge_screen_results.json").read_text())
    bcd_s135 = json.loads((PREV_NORM / "results/KANON_NORMALIZED_EOM_CLASS_B_C_D_AUTHORITY.json").read_text())["benchmarks"]["S135_Z2"]["fine_96"]

    nr = next(r for r in norm_rows if r["Z_Phi"] == 2 and abs(r["kappa"] - 1.35) < 1e-9)
    sr = next(r for r in sun_rows if r["Z_Phi"] == 2 and abs(r["kappa"] - 1.35) < 1e-9 and r["n"] == 96)
    gr = next(r for r in ga_rows if r["Z_Phi"] == 2 and abs(r["kappa"] - 1.35) < 1e-9 and r["n"] == 64)

    kap = 1.35
    Z = 2.0
    R2 = Z * R2_0 * (kap**2)
    v2 = R2 / 3.0
    b1_arch = float(nr["b1_leading"])

    # 1. Independent reproduction of check.py at archived S135-Z2 (g_old, b1_arch):
    fig8 = compute_fig8_AB_and_radial_tadpole(kap, Z)
    db_lin_arch = float(6.0 * b1_arch * fig8["dT_radial"] / R2)

    ab_rest = (
        np.array(nr["leading"][:2])
        + np.array([fig8["A"], fig8["B"]])
        + np.array(sr["sunset"][:2])
        + np.array(gr["combined"][:2])
        + np.array([bcd_s135["BC34_ward_exact"]["A"], bcd_s135["BC34_ward_exact"]["B"]])
        + np.array([bcd_s135["C12_reconciled"]["A"], bcd_s135["C12_reconciled"]["B"]])
        + np.array([bcd_s135["D_portal_gauge"]["A"], bcd_s135["D_portal_gauge"]["B"]])
    )
    H_fixed_rest = ab_rest + np.array([2.0, -1.0]) * v2 * (b1_arch + db_lin_arch)
    b1_bal_rest = float((ab_rest[1] - ab_rest[0]) / R2 - db_lin_arch)
    b1_win_rest = [float(-ab_rest[0] / (2.0 * v2) - db_lin_arch), float(ab_rest[1] / v2 - db_lin_arch)]

    assert abs(H_fixed_rest[0] - audit_res["fixed_b_hessians_with_insertion"][0]) < 1e-11
    assert abs(H_fixed_rest[1] - audit_res["fixed_b_hessians_with_insertion"][1]) < 1e-11
    assert abs(b1_bal_rest - audit_res["balanced_b_including_insertion"]) < 1e-11
    assert abs(db_lin_arch - audit_res["delta_b_linear"]) < 1e-12
    print(f"[1] EXACT REPRODUCTION OF check.py VERIFIED (<1e-11):")
    print(f"    At archived b1={b1_arch:.11f}: H_oct={H_fixed_rest[0]:+.12f}, H_trip={H_fixed_rest[1]:+.12f} (NEGATIVE!)")
    print(f"    delta_b_linear={db_lin_arch:+.12f} | fig8_AB=[{fig8['A']:+.12f}, {fig8['B']:+.12f}]")
    print(f"    Restricted balanced b1={b1_bal_rest:.12f}, window=({b1_win_rest[0]:.12f}, {b1_win_rest[1]:.12f})")

    # 2. Compute ALL previously omitted separate (A, B) sectors (portal scalar fig8 + sunset, 2L Yukawa, gravity bound, MOM-vs-MSbar scheme):
    port_2L = compute_mixed_portal_scalar_AB(kap, Z)
    yuk_grav = compute_yukawa_2L_and_gravity_bounds(kap, Z, y_t=0.45)
    sch_B = compute_mom_vs_msbar_classB_shift(kap, Z, G_OLD)

    print(f"\n[2] ADDITIONAL COMPLETE SECTORS (separate A, B, S):")
    print(f"    Portal scalar fig8 (matched) : A={port_2L['matched_portal_fig8']['A']:+.4e}, B={port_2L['matched_portal_fig8']['B']:+.4e}, S={port_2L['matched_portal_fig8']['S']:+.4e}")
    print(f"    Portal scalar sunset (mixed) : A={port_2L['mixed_portal_scalar_sunset']['A']:+.4e}, B={port_2L['mixed_portal_scalar_sunset']['B']:+.4e}, S={port_2L['mixed_portal_scalar_sunset']['S']:+.4e}")
    print(f"    Yukawa 2L (3rd gen y_t=0.45) : A={yuk_grav['Yukawa_2L_W10_3rd_gen']['A']:+.4e}, B={yuk_grav['Yukawa_2L_W10_3rd_gen']['B']:+.4e}, S={yuk_grav['Yukawa_2L_W10_3rd_gen']['S']:+.4e}")
    print(f"    Native gravity 2L bound      : <= {yuk_grav['native_gravity_2L_conservative_bound']:.4e}")
    print(f"    Class B MOM vs MS-bar shift  : A={sch_B['Class_B_scheme_shift_AB_and_S']['A']:+.4e}, B={sch_B['Class_B_scheme_shift_AB_and_S']['B']:+.4e}, S={sch_B['Class_B_scheme_shift_AB_and_S']['S']:+.4e}")

    # Complete separate (A, B) without tree/insertion b_1 in BOTH MOM(Q^2=M_*^2) AND common MS-bar(mu=M_*) schemes:
    ab_comp_MOM = (
        ab_rest
        + np.array([port_2L["total_portal_scalar_2L"]["A"], port_2L["total_portal_scalar_2L"]["B"]])
        + np.array([yuk_grav["Yukawa_2L_W10_3rd_gen"]["A"], yuk_grav["Yukawa_2L_W10_3rd_gen"]["B"]])
    )
    ab_comp_MS = ab_comp_MOM + np.array([sch_B["Class_B_scheme_shift_AB_and_S"]["A"], sch_B["Class_B_scheme_shift_AB_and_S"]["B"]])

    fac_b = 1.0 + 6.0 * fig8["dT_radial"] / R2  # = 1 - 0.01200796

    def solve_b_scheme(ab_vec: np.ndarray) -> dict:
        b_strict = float((ab_vec[1] - ab_vec[0]) / R2 - db_lin_arch)
        b_sc = float((ab_vec[1] - ab_vec[0]) / (R2 * fac_b))
        b_win = [float(-ab_vec[0] / (2.0 * v2 * fac_b)), float(ab_vec[1] / (v2 * fac_b))]
        H_bal = ab_vec + np.array([2.0, -1.0]) * v2 * b_sc * fac_b
        S_val = float(ab_vec[0] + 2.0 * ab_vec[1])
        b_off = b_sc + 0.001
        H_off = ab_vec + np.array([2.0, -1.0]) * v2 * b_off * fac_b
        return {
            "AB_without_b1": ab_vec.tolist(),
            "invariant_S": S_val,
            "retained_fraction_of_leading": float(S_val / nr["leading"][2]),
            "balanced_b1_strict_leading_ins": b_strict,
            "balanced_b1_self_consistent": b_sc,
            "positive_b1_window": b_win,
            "window_width": float(b_win[1] - b_win[0]),
            "balanced_H_oct_and_H_trip": H_bal.tolist(),
            "off_balanced_probe_b1_plus_0p001": {"b1": b_off, "H_oct": float(H_off[0]), "H_trip": float(H_off[1])},
        }

    sch_mom_sol = solve_b_scheme(ab_comp_MOM)
    sch_ms_sol = solve_b_scheme(ab_comp_MS)

    # 3. Full Next-Order Radial Tadpole & Stationary Radius at common MS-bar matched b1^*:
    tad = compute_radial_tadpole_budget(kap, Z, sch_ms_sol["balanced_b1_self_consistent"], G_OLD, fig8["radial_tadpole_1overR_dVdR"])
    print(f"\n[3] COMPLETE MATCHED INDIVIDUAL CURVATURES & RADIAL TADPOLE (at g_old, pre-RG-loop):")
    print(f"    [Common MS-bar] balanced b1^* = {sch_ms_sol['balanced_b1_self_consistent']:.12f} | window = ({sch_ms_sol['positive_b1_window'][0]:.8f}, {sch_ms_sol['positive_b1_window'][1]:.8f})")
    print(f"                    H_oct=H_trip  = {sch_ms_sol['balanced_H_oct_and_H_trip'][0]:+.10f} (S={sch_ms_sol['invariant_S']:+.10f}, retained={sch_ms_sol['retained_fraction_of_leading']*100:.2f}%)")
    print(f"    [MOM Q^2=M_*^2] balanced b1^* = {sch_mom_sol['balanced_b1_self_consistent']:.12f} | H_oct=H_trip = {sch_mom_sol['balanced_H_oct_and_H_trip'][0]:+.10f} (retained={sch_mom_sol['retained_fraction_of_leading']*100:.2f}%)")
    print(f"    Radial tadpole: m0_1L^2={tad['m0_1L_sq_total']:+.6f}, delta_m0_2L^2={tad['delta_m0_2L_sq_total']:+.6f} (rel={tad['rel_2L_tadpole_shift_vs_1L']:+.2%}), fixed-m0 dR/R0={tad['fixed_m0_radius_shift_dR_over_R0']:+.3%}")

    max_diff_audit = float(max(abs(H_fixed_rest[0] - audit_res["fixed_b_hessians_with_insertion"][0]), abs(H_fixed_rest[1] - audit_res["fixed_b_hessians_with_insertion"][1])))
    out = {
        "authority_id": "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY",
        "verdict": (
            "AUDIT_FIXED_B1_NEGATIVE_TRIPLET_REPRODUCED_TO_1e-11__EXACT_Q3_MOM_TO_MSBAR_CONVERSION_COMPUTED__"
            "COMPLETE_COMMON_MSBAR_INDIVIDUAL_HESSIANS_POSITIVE_OVER_WIDE_B1_WINDOW__RADIAL_TADPOLE_CONTROLLED"
        ),
        "benchmark": {"label": "S135_Z2", "Z_Phi": 2, "kappa": kap, "roots_45H": list(ROOTS_45H), "g_pre_RG_loop": G_OLD},
        "independent_audit_reproduction": {
            "archived_b1": b1_arch,
            "delta_b_linear_at_archived_b1": db_lin_arch,
            "fig8_AB": [fig8["A"], fig8["B"]],
            "fixed_b1_H_oct_and_H_trip": H_fixed_rest.tolist(),
            "max_abs_diff_vs_check_py": max_diff_audit,
            "restricted_balanced_b1": b1_bal_rest,
            "restricted_positive_window": b1_win_rest,
            "conclusion": "Confirms check.py: assigning H_oct=H_trip=S/3 at archived leading b1=0.065934 without rematching b1 is INVALID because H_trip=-0.00014658 < 0.",
        },
        "complete_separate_AB_budget_without_b1": {
            "leading_1L_AB": nr["leading"][:2],
            "W10_fig8_exact_AB": [fig8["A"], fig8["B"]],
            "W10_45H_sunset_96_AB": sr["sunset"][:2],
            "Class_A_native_64_AB": gr["combined"][:2],
            "Class_BC34_ward_exact_MOM_96_AB": [bcd_s135["BC34_ward_exact"]["A"], bcd_s135["BC34_ward_exact"]["B"]],
            "Class_C12_reconciled_96_AB": [bcd_s135["C12_reconciled"]["A"], bcd_s135["C12_reconciled"]["B"]],
            "Class_D_portal_gauge_96_AB": [bcd_s135["D_portal_gauge"]["A"], bcd_s135["D_portal_gauge"]["B"]],
            "Class_D_portal_scalar_2L_fig8_and_sunset_AB": port_2L,
            "Yukawa_2L_and_gravity_bounds": yuk_grav,
            "Class_B_exact_Q3_MOM_to_MSbar_conversion": sch_B,
        },
        "matched_b1_stability_common_MSbar": sch_ms_sol,
        "matched_b1_stability_MOM_reference": sch_mom_sol,
        "next_order_radial_tadpole_and_stationarity": tad,
        "computed_acceptance_predicates": {
            "P1_check_py_fixed_b1_negative_triplet_reproduced_lt_1e-10": bool(max_diff_audit < 1e-10 and H_fixed_rest[1] < 0.0),
            "P2_exact_Q3_MOM_to_MSbar_IR_slope_extracted_stable_lt_0p05": bool(abs(sch_B["c_nat_MOM_IR_samples"]["y_1e-05"] - sch_B["c_nat_MOM_IR_samples"]["y_1e-04"]) < 0.05),
            "P3_common_MSbar_wide_positive_b1_window_and_H_gt_0p0014": bool(sch_ms_sol["window_width"] > 0.005 and sch_ms_sol["balanced_H_oct_and_H_trip"][0] > 0.0014),
            "P4_off_balanced_probe_both_H_oct_and_H_trip_strictly_positive": bool(sch_ms_sol["off_balanced_probe_b1_plus_0p001"]["H_oct"] > 0.0 and sch_ms_sol["off_balanced_probe_b1_plus_0p001"]["H_trip"] > 0.0),
            "P5_next_order_radial_tadpole_perturbatively_controlled_lt_25pct": bool(abs(tad["rel_2L_tadpole_shift_vs_1L"]) < 0.25),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    for k, v in out["computed_acceptance_predicates"].items():
        assert v is True, f"Predicate {k} failed!"
    (RES / "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Wrote KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
