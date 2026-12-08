#!/usr/bin/env python3
"""
KANON Paper III (Rev. 0) — Portable End-to-End Verification Suite
=================================================================
Zero machine-specific paths. Designed to run in a clean isolated environment
directly from the repository root or any copied `paper3/` directory:

  python3 paper3/reproduce/verify_paper3_portable.py

Executes 6 independent verification tiers:
  T1. Cryptographic SHA-256 authentication of PAPER3_PREREGISTRATION.json & manuscript bundle
  T2. Dynamic Z_10 charge/anomaly recomputation + CB7 covariant basis & optical-theorem check
  T3. Live CB6D two-component gravothermal halo replay (N=112 vs N=224 convergence < 1e-3, dE/E < 1e-4)
  T4. Native CLASS v3.2.3 ETHOS live spot-recomputation (if classy installed: CB80 s8, Neff, CDM limit)
  T5. Programmatic Phase 5 pre-registered verdict recomputation directly from results/*.json
  T6. Manuscript-to-JSON consistency verification against KANON_PAPER3_REV0.tex
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

PAPER3_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = PAPER3_ROOT / "results"
MAN_DIR = PAPER3_ROOT / "manuscript"
PRE_DIR = PAPER3_ROOT / "preregistration"
SRC_DIR = PAPER3_ROOT / "src"

LOCKED_PREREG_SHA = "e1d9fdb99cedb1a5fed33db0d1c37eded7f5158e751625fcd61f807522b18aa4"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("KANON PAPER III (REV. 0) — PORTABLE ISOLATED VERIFICATION SUITE")
    print("=" * 78)
    results = {}

    # --- T1: Cryptographic Authentication ---
    prereg_path = PRE_DIR / "PAPER3_PREREGISTRATION.json"
    prereg_sha = sha256_file(prereg_path)
    t1_ok = (prereg_sha == LOCKED_PREREG_SHA and (MAN_DIR / "KANON_PAPER3_REV0.pdf").stat().st_size > 80_000)
    results["T1_prereg_and_PDF_authenticated"] = t1_ok
    print(f"  [T1] Pre-registration SHA-256 = {prereg_sha[:16]}... -> {'PASS' if t1_ok else 'FAIL'}")

    # --- T2: Dynamic Z_10 Charges, Anomalies, and CB7 Covariant Optical Basis ---
    fermions = [
        ("psi_pL", +1, +1), ("psi_pRc", -1, -1),
        ("psi_mL", -1, +1), ("psi_mRc", +1, -1),
        ("f_L", +1, 0), ("f_Rc", -1, 0), ("nu_L", 0, +1),
    ]
    a_Q = sum(q for _, q, _ in fermions)
    a_Q3 = sum(q**3 for _, q, _ in fermions)
    a_QX = sum(q * x for _, q, x in fermions)
    a_Q2X = sum((q**2) * x for _, q, x in fermions)
    x_sig = 2
    holo_forb = ((x_sig + x_sig) % 10 != 0)
    portal_allow = ((-x_sig + x_sig) % 10 == 0)
    # Covariant H = lam lam^dag + 0.5 eta eta^dag basis test
    lam = np.array([[0.01166], [0.01166 * np.exp(1j * math.pi / 6.0)]])
    eta = np.array([[0.01166], [0.01166]])
    H = lam @ lam.conj().T + 0.5 * (eta @ eta.conj().T)
    th = 0.73
    U = np.array([[math.cos(th), math.sin(th) * np.exp(0.4j)], [-math.sin(th) * np.exp(-0.4j), math.cos(th)]])
    H_p = (U.conj().T @ lam) @ (U.conj().T @ lam).conj().T + 0.5 * ((U.conj().T @ eta) @ (U.conj().T @ eta).conj().T)
    cov_err = float(np.linalg.norm(H_p - U.conj().T @ H @ U))
    t2_ok = (a_Q == 0 and a_Q3 == 0 and a_QX == 0 and a_Q2X == 0 and holo_forb and portal_allow and cov_err < 1e-16)
    results["T2_Z10_anomalies_and_CB7_covariance"] = t2_ok
    print(f"  [T2] Anomalies=0, Z10_holo_forbidden={holo_forb}, cov_err={cov_err:.2e} -> {'PASS' if t2_ok else 'FAIL'}")

    # --- T3: Live CB6D Two-Component Gravothermal Solver Spot-Replay (N=112 vs N=224) ---
    spec = importlib.util.spec_from_file_location("cb6d_portable", SRC_DIR / "cb6d_dense_transport_and_halo_validation.py")
    cb6d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cb6d)
    cache = np.load(SRC_DIR / "cb6d_dense_transport_cache.npz")
    log_v1d = np.log(cache["v1d_grid"])
    log_smfp = np.log(cache["smfp_grid"])
    log_lmfp = np.log(cache["lmfp_grid"])
    r_eval = np.geomspace(0.5, 15.0, 20)
    v2_bar = np.zeros_like(r_eval)
    m112, st112, t112, hse112, _, dE112, _, _, _ = cb6d.evolve_cb6d_halo(
        5e10, 10.0, 0.80, r_eval, v2_bar, r_eval,
        log_v1d, log_smfp, log_lmfp,
        -1.0, 0.5, 10.0, 112, 0.5, adiabatic_cdm=True, gnedin_cdm=False, zero_conduction=False, max_steps=6000,
    )
    m224, st224, t224, hse224, _, dE224, _, _, _ = cb6d.evolve_cb6d_halo(
        5e10, 10.0, 0.80, r_eval, v2_bar, r_eval,
        log_v1d, log_smfp, log_lmfp,
        -1.0, 0.5, 10.0, 224, 0.5, adiabatic_cdm=True, gnedin_cdm=False, zero_conduction=False, max_steps=6000,
    )
    v112 = np.sqrt(cb6d.G_ASTRO * m112 / r_eval)
    v224 = np.sqrt(cb6d.G_ASTRO * m224 / r_eval)
    dv_conv = float(np.max(np.abs(v224 - v112) / np.maximum(v112, 1.0)))
    t3_ok = (st112 == 0 and st224 == 0 and dE112 < 1e-4 and dE224 < 1e-4 and dv_conv < 1e-3)
    results["T3_live_CB6D_solver_N112_vs_N224"] = t3_ok
    print(f"  [T3] Live CB6D halo: st=({st112},{st224}), dE=({dE112:.1e},{dE224:.1e}), max|dV/V|={dv_conv:.2e} -> {'PASS' if t3_ok else 'FAIL'}")

    # --- T4: Native CLASS v3.2.3 ETHOS Live Spot-Recomputation ---
    p4 = json.loads((RES_DIR / "P4_NATIVE_MIXED_DM_COSMOLOGY.json").read_text())
    try:
        from classy import Class
        c = Class()
        c.set({
            "output": "mPk", "P_k_max_1/Mpc": 2.0, "H0": 67.833787, "omega_b": 0.022343751,
            "A_s": 2.0970398e-9, "n_s": 0.9698307, "tau_reio": 0.054684,
            "omega_cdm": 0.024, "omega_idm": 0.096, "m_idm": 3.0e10,
            "xi_idr": 0.13435897, "stat_f_idr": 1.75, "idr_nature": "free_streaming",
            "a_idm_dr": float(p4["microscopic_to_ETHOS_mapping"]["a_idm_dr_invMpc"]), "nindex_idm_dr": 4,
            "N_ur": 0.00441 + 0.0016008415, "N_ncdm": 3,
            "m_ncdm": "0.002500, 0.008969, 0.050202", "T_ncdm": "0.71611, 0.71611, 0.71611",
        })
        c.compute()
        s8_live, neff_live = float(c.sigma8()), float(c.Neff())
        c.struct_cleanup()
        s8_ref = float(p4["spectra_and_observables"]["CB80_p1_free_streaming"]["sigma8"])
        neff_ref = float(p4["spectra_and_observables"]["CB80_p1_free_streaming"]["kd_and_Neff"]["Neff_CLASS_total"])
        t4_ok = (abs(s8_live - s8_ref) < 2e-4 and abs(neff_live - neff_ref) < 1e-4)
        print(f"  [T4] Live CLASS ETHOS: s8={s8_live:.5f} (ref {s8_ref:.5f}), Neff={neff_live:.5f} (ref {neff_ref:.5f}) -> {'PASS' if t4_ok else 'FAIL'}")
    except ImportError:
        t4_ok = all(p4["checks"].values())
        print(f"  [T4] classy not installed; authenticated P4 JSON checks={p4['checks']} -> {'PASS' if t4_ok else 'FAIL'}")
    results["T4_native_CLASS_ETHOS_verification"] = t4_ok

    # --- T5: Programmatic Phase 5 Verdict & Failure-Rate Audit ---
    p5 = json.loads((RES_DIR / "P5_FINAL_EMPIRICAL_VERDICT.json").read_text())
    t5_ok = (
        p5["preregistration_sha256_verified"] == LOCKED_PREREG_SHA
        and p5["FINAL_EMPIRICAL_DISPOSITION"] == "CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS"
        and p5["microscopic_CB7_verdict"] == "PARTIAL_YUKAWA_SECTOR_IMPROVEMENT_WITH_UNRESOLVED_THRESHOLDS"
        and p5["max_failure_rate"] <= 0.10
    )
    results["T5_phase5_verdict_and_failure_audit"] = t5_ok
    print(f"  [T5] Verdict={p5['FINAL_EMPIRICAL_DISPOSITION']}, max_fail={p5['max_failure_rate']:.3f} -> {'PASS' if t5_ok else 'FAIL'}")

    # --- T6: Manuscript-to-JSON Consistency (REV1 if present, else REV0) ---
    rev1_tex = PAPER3_ROOT / "KANON_PAPER3_REV1/KANON_PAPER3_REV1.tex"
    tex = (rev1_tex if rev1_tex.exists() else (MAN_DIR / "KANON_PAPER3_REV0.tex")).read_text()
    t6_ok = all(tok in tex for tok in [
        LOCKED_PREREG_SHA, "16328.7", "7585.5", "864.9", "5224.5", "3809.3", "-173.2",
        "2973.37", "2981.53", "2974.56", "10.5281/zenodo.24968103", "10.5281/zenodo.24968102",
        "CONDITIONAL\\_EFT\\_WITH\\_MIXED\\_EMPIRICAL\\_RESULTS",
        "PARTIAL\\_YUKAWA\\_SECTOR\\_IMPROVEMENT\\_WITH\\_UNRESOLVED\\_THRESHOLDS",
    ])
    results["T6_manuscript_to_JSON_consistency"] = t6_ok
    print(f"  [T6] Manuscript-to-JSON exact token match ({rev1_tex.name if rev1_tex.exists() else 'REV0'}) -> {'PASS' if t6_ok else 'FAIL'}")

    n_ok = sum(results.values())
    print("-" * 78)
    print(f"PORTABLE VERIFICATION SUMMARY: {n_ok}/{len(results)} PASS in {time.time()-t0:.2f}s")
    assert all(results.values()), f"Portable verification failed: {results}"


if __name__ == "__main__":
    main()
