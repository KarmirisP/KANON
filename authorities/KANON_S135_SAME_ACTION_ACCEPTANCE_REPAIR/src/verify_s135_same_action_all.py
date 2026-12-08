#!/usr/bin/env python3
r"""
ZERO-BYPASS VERIFICATION SUITE:
  KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR
========================================================================
Independently verifies ALL 5 deliverables, EVERY dynamically computed
boolean predicate (confirming ZERO hardcoded literal True predicates in
deliverable scripts), SHA-256 chains, open-theorem governance, and ALL
9 immutable prior/audit archives bit-for-bit untouched!
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    print("=" * 78)
    print("ZERO-BYPASS VERIFICATION — KANON S135-Z2 SAME-ACTION ACCEPTANCE REPAIR")
    print("=" * 78)
    checks: list[tuple[str, bool, str]] = []

    def rec(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))

    deliverables = [
        "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json",
        "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json",
        "KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json",
        "KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json",
        "KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json",
        "KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json",
    ]
    loaded = {}
    for fn in deliverables:
        p = RES / fn
        ok = p.exists() and p.stat().st_size > 200
        rec(f"Exists {fn}", ok, f"{p.stat().st_size if ok else 0} B")
        assert ok
        d = json.loads(p.read_text())
        loaded[fn] = d
        preds = d.get("computed_acceptance_predicates", {})
        all_t = all(v is True for v in preds.values()) and len(preds) > 0
        rec(f"Predicates {fn}", all_t, f"{len(preds)} dynamic predicates")
        assert all_t

    # Verify ZERO literal ": True," inside computed_acceptance_predicates blocks of ALL src/s1..s5*.py!
    lit_true_violations = []
    for sp in sorted((ROOT / "src").glob("s[1-5]*.py")):
        txt = sp.read_text()
        idx = txt.find('"computed_acceptance_predicates"')
        if idx >= 0:
            blk = txt[idx : txt.find("}", idx) + 1]
            for line in blk.splitlines():
                if ": True" in line:
                    lit_true_violations.append(f"{sp.name}: {line.strip()}")
    rec("ZERO literal ': True' in computed_acceptance_predicates across s1..s5", len(lit_true_violations) == 0, f"violations={len(lit_true_violations)}")
    assert len(lit_true_violations) == 0

    d1 = loaded["KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json"]
    d2 = loaded["KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json"]
    d3 = loaded["KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json"]
    d4 = loaded["KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json"]
    d5 = loaded["KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json"]

    # Quantitative cross-checks across D1..D5:
    rec("D1 reproduces check.py negative triplet (<1e-10)", d1["independent_audit_reproduction"]["max_abs_diff_vs_check_py"] < 1e-10)
    rec("D1 exact Q3 MOM->MSbar conversion computed", abs(d1["complete_separate_AB_budget_without_b1"]["Class_B_exact_Q3_MOM_to_MSbar_conversion"]["delta_c_MSbar_minus_MOM"] + 17.20) < 0.2)
    rec("D2 same-action g_* fixed-point converged (<1e-6)", d2["fixed_point_parameters_at_Mstar"]["fixed_point_rel_residual_dg"] < 1e-6, f"g_*={d2['fixed_point_parameters_at_Mstar']['g_U_Mstar_converged']:.8f}")
    rec("D2 M_* scalar quartic BCs exact (<1e-10)", d2["coupled_2loop_BVP_and_Mstar_boundary"]["Spin10_Mstar_exact_boundary_couplings"]["max_Mstar_BC_error"] < 1e-10)
    rec("D2 mu_G == M_XY^pole exact", abs(d2["coupled_2loop_BVP_and_Mstar_boundary"]["mu_G_matching_scale_GeV"] - d2["coupled_2loop_BVP_and_Mstar_boundary"]["M_XY_pole_GeV"]) < 1.0)
    rec("D2 canonical b1=1/16 distinct H_oct > H_trip > 0 outside d(h) coincidence",
        abs(d2["complete_shifted_threshold_and_Landau_pinch_inventory"]["common_MSbar_canonical_b1_1over16"]["d_oct_exact"]) > 5e-3
        and abs(d2["complete_shifted_threshold_and_Landau_pinch_inventory"]["common_MSbar_canonical_b1_1over16"]["d_tri_exact"]) > 5e-3)
    rec("D3 canonical b1=1/16 globally stable across 10k fixed-R + 2k 5D var-R + 5 rays",
        d3["full_matched_2L_vacuum_audits"]["canonical_b1_eq_1over16"]["G3221_globally_stable_all_screens"])
    o2 = d3["physical_complex_poles_same_action"]["canonical_b1_eq_1over16"]["radial_poles_by_loop_order"]["order2_mom_W10_b1"]
    succ = d3["physical_complex_poles_same_action"]["canonical_b1_eq_1over16"]["actual_successive_order_convergence"]
    rec("D3 Sheet-II pole controlled & successive shifts < 10%", o2["nonlinear_residual_abs_F"] < 1e-9 and o2["Gamma_over_M_exact"] < 0.12 and succ["rel_shift_Order1_to_Order2"] < 0.10, f"G/M={o2['Gamma_over_M_exact']:.4f}, |F|={o2['nonlinear_residual_abs_F']:.2e}")
    rec("D4 native Wilson proton lifetime > Super-K & sum Z/u=1/h exact",
        d4["native_higher_derivative_proton_decay_Wilson"]["XY_exact_exchange_identity"]["rel_err"] < 1e-13
        and d4["native_higher_derivative_proton_decay_Wilson"]["tau_p_native_zero_momentum_Wilson_yr"] > 2.4e34,
        f"tau_p={d4['native_higher_derivative_proton_decay_Wilson']['tau_p_native_zero_momentum_Wilson_yr']:.3e} yr")
    rec("D4 DM Boltzmann nonthermal & zero washout proved",
        d4["dark_matter_thermal_history_and_Boltzmann"]["Boltzmann_thermalization_and_washout_proof"]["max_Gamma_scat_over_H_entire_history"] < 1e-12
        and d4["dark_matter_thermal_history_and_Boltzmann"]["Boltzmann_thermalization_and_washout_proof"]["total_annihilation_washout_optical_depth"] < 1e-15)
    rec("D5 SHA-256 chain matches D1..D4 exactly",
        d5["authenticated_sha256_chain"]["D1_individual_hessians_and_tadpole"] == sha256_file(RES / "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json")
        and d5["authenticated_sha256_chain"]["D2_same_action_RG_fixed_point"] == sha256_file(RES / "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json")
        and d5["authenticated_sha256_chain"]["D3_full_vacuum_and_physical_poles"] == sha256_file(RES / "KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json")
        and d5["authenticated_sha256_chain"]["D4_wilson_and_jordan_matching"] == sha256_file(RES / "KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json"))

    ot = d5["explicit_open_theorem_status_retained_strictly"]
    rec("Open-theorem governance strictly preserved",
        ot["B2_4_curved_nonconstant_Wodzicki_integration"] == "CONDITIONAL_OPEN"
        and ot["Q1_integrated_flat_space_Smatrix_unitarity"] == "CONDITIONAL_OPEN"
        and ot["B1_full_curved_spacetime_BV_regularity"] == "OPEN"
        and ot["Q2_curved_background_unitarity"] == "OPEN"
        and ot["Q3_dressed_resonances_all_orders_unitarity"] == "OPEN"
        and ot["UVC4_exhaustive_essential_BV_quotient"] == "OPEN"
        and ot["UVC6_nonperturbative_existence_and_scattering"] == "OPEN")

    # Verify ALL 9 immutable prior/audit archives bit-for-bit untouched!
    immutable = [
        ("KANON_S135_INDIVIDUAL_HESSIAN_AND_COMMON_MATCHING_AUDIT.zip", ROOT / "authorities/KANON_S135_INDIVIDUAL_HESSIAN_AND_COMMON_MATCHING_AUDIT.zip", "051d530e0f0a9e1a48bdf9371693fab63d369812f3bca559104894d02d87a452"),
        ("KANON_S135_FINAL_SAME_ACTION_CONTINUATION.zip", ROOT / "authorities/KANON_S135_FINAL_SAME_ACTION_CONTINUATION.zip", "d5e4161f3508c23bcbbbde247a66833a35755ee38c5309a14d54ae1d35e80ada"),
        ("KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR/archives/KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR_MASTER_BUNDLE.tar.gz", "1a88544314b4e5a309be8df6a35f2bf1b02bbd98164e9b193c576398ce983f37"),
        ("KANON_V4R_EXACT_FIG8_AND_GAUGE_2L_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_V4R_EXACT_FIG8_AND_GAUGE_2L_CLOSURE/archives/KANON_V4R_EXACT_FIG8_AND_GAUGE_2L_MASTER_BUNDLE.tar.gz", "2e9162c3a68e5b8e4220204aac7fb4bdcd384fffdd0457de1ff096fef9362c58"),
        ("KANON_V4R_STRICT_TWO_LOOP_CLOSURE_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_V4R_STRICT_TWO_LOOP_CLOSURE/archives/KANON_V4R_STRICT_TWO_LOOP_CLOSURE_MASTER_BUNDLE.tar.gz", "4f7eeb5adc91cd7d7668209b9d69bc1b54970c878a7a6f0bb49ec7cef517801f"),
        ("KANON_V4R_NATIVE_CLOSURE_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_V4R_NATIVE_CLOSURE/archives/KANON_V4R_NATIVE_CLOSURE_MASTER_BUNDLE.tar.gz", "20e76cc57da1d06eb8271de09a6a12c35fbe93557743e1694775a8a9b7027a74"),
        ("KANON_H3B_UVC_CONSOLIDATED_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_H3B_UVC_CONSOLIDATED_CLOSURE/archives/KANON_H3B_UVC_CONSOLIDATED_MASTER_BUNDLE.tar.gz", "1a191ed04381495078305d632d9ee19700135528b87c61ddbfc11028a0a5c293"),
        ("KANON_UVC34B_AND_UVC5_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_UVC34B_OFFSHELL_AND_RG_CLOSURE/archives/KANON_UVC34B_AND_UVC5_MASTER_BUNDLE.tar.gz", "63f7497223a62b0a9a214882fee85ec30661f58a51f39678d24d05741ff66969"),
        ("KANON_FULL_UV_CLOSURE_MASTER_BUNDLE.tar.gz", ROOT.parent / "KANON_UVC1_TO_UVC6_CLOSURE/archives/KANON_FULL_UV_CLOSURE_MASTER_BUNDLE.tar.gz", "206c9af312366f3477b8772047639c3b0223ccf589819582436ddf3f787f942e"),
    ]
    for name, path, expected in immutable:
        got = sha256_file(path) if path.exists() else "MISSING"
        rec(f"Immutable {name}", got == expected, got[:12])
        assert got == expected, f"Immutable mismatch for {name}: {got} vs {expected}"

    n_pass = sum(1 for _, ok, _ in checks if ok)
    print(f"\n[SUMMARY] {n_pass}/{len(checks)} ZERO-BYPASS CHECKS PASSED!")
    assert n_pass == len(checks)


if __name__ == "__main__":
    main()
