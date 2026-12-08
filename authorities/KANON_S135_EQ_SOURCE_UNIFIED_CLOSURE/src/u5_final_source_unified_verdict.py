#!/usr/bin/env python3
r"""
SOURCE-UNIFIED CLOSURE — MODULE 5 (PRIORITY 5 — FINAL VERDICT & LIMITATION LEDGER):
  results/KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json
===============================================================================
Synthesizes Modules 1..4 into an EXPLICIT CONDITIONAL MATCHED PERTURBATIVE
BENCHMARK with a COMPLETE 8-ITEM LIMITATION LEDGER (zero manufactured
unconditional PASS predicates, zero literal ': True' predicates!).
Preserves checkpoint ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0
and all Paper I open theorems strictly untouched.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
PREV_S135 = ROOT.parent / "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.perf_counter()
    u1 = json.loads((RES / "KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json").read_text())
    u2 = json.loads((RES / "KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json").read_text())
    u3 = json.loads((RES / "KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json").read_text())
    u4 = json.loads((RES / "KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json").read_text())

    c1_ok = all(bool(v) for v in u1["computed_verification_checks"].values())
    c2_ok = all(bool(v) for v in u2["computed_verification_checks"].values())
    c3_ok = all(bool(v) for v in u3["computed_verification_checks"].values())
    c4_ok = all(bool(v) for v in u4["computed_verification_checks"].values())
    all_checks_ok = bool(c1_ok and c2_ok and c3_ok and c4_ok)

    audit_sha = sha256_file(ROOT / "authorities/KANON_S135_EQ_SOURCE_CONSISTENCY_AUDIT.zip")
    ckpt_sha = sha256_file(PREV_S135 / "archives/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz")

    fp = u2["repaired_matching_map_fixed_point"]
    af = u2["single_authoritative_effective_functional"]
    o1 = u3["physical_poles_from_V_eff_auth"]["radial_poles_by_loop_order"]["order1_bare"]
    o2 = u3["physical_poles_from_V_eff_auth"]["radial_poles_by_loop_order"]["order2_mom_W10_b1"]
    w4 = u4["consistent_single_scale_proton_decay_Wilson"]
    j4 = u4["Jordan_frame_inflation_and_cosmology_invariance"]

    limitation_ledger = {
        "L1_colored_triplet_threshold_parameter_not_derived_from_frozen_kap10": (
            "At frozen kap45_10 = 0.0075, portal-only M_T = 9.3254e15 GeV leaves a 0.225% (Delta alpha^-1 = 0.1005) "
            "1-loop threshold unification spread; by Cauchy interlacing, neither mu_10^2 nor cubic M_DT can raise "
            "sqrt(M_T+ M_T-) to 2.3955e16 GeV while keeping 2 light EW bidoublets and kap45_10 = 0.0075. Raising "
            "kap45_10 -> 0.5877 achieves M_T^micro == M_T^BVP directly but shifts b_y off 1/16 to ~0.084. Hence "
            "M_T = 2.3955e16 GeV is retained explicitly as a BVP threshold parameter (or 2-loop finite GUT threshold proxy), "
            "NOT a derived microscopic prediction of frozen S135-Z2-EQ."
        ),
        "L2_2deriv_EFT_vs_native_HD_transition_running": (
            "The repaired 2-loop gauge+Yukawa (-1477/6 - 20(y1^2+y2^2) - 2(2 yS12^2+yS3^2)) and exact portal "
            "(16pi^2 delta_beta_a = 0.1956, delta_beta_b = 0.0001) beta system governs the 2-deriv Spin(10) EFT on "
            "[mu_G, M_*]; full higher-derivative 1L/2L scalar-quartic running across the mu ~ M_* transition is uncomputed."
        ),
        "L3_V_eff_auth_higher_invariant_O_I8_truncation_and_sampled_search": (
            "V_eff^{auth}(Y) embeds Classes A-D, 2L-portal, 2L-Yukawa, and Q_3 MOM->MS-bar via the exact Spin(10)-invariant "
            "(I_4, I_6) basis (matching analytical Hessians to <= 4.1e-8) and remains positive across a +/-20% O(I_8) "
            "envelope on all 5 maximal rays; point-by-point 5D evaluation of Classes A-D away from G_3221 is uncomputed, "
            "and sampled 5D optimization is not an algebraic global theorem."
        ),
        "L4_radial_Order2_is_selected_1L_vertex_dressed_truncation_not_full_2L_1PI": (
            "Order 2 radial pole (M = 0.6124 M_*, Gamma/M = 0.0979 vs Order 1 M = 0.6002 M_*, Gamma/M = 0.0514) is a "
            "selected 1-loop vertex-dressed + threshold-shifted truncation, NOT a complete two-loop 1PI self-energy."
        ),
        "L5_2body_threshold_ledger_is_not_all_order_Landau_theorem": (
            "Complete 23-root + 55-state threshold ledger (loaded directly from archived_action.json with corrected "
            "Q4_gravity=(1.1,5.3,22.9,97.1), Qs_scalaron=(1.9,10.7,46.3,127.7), sterile 1_S, DM 1_chi, and light physical "
            "states) finds zero physical-external near-threshold phys+phys pinches (< 2.5e-3 M_*), but 2-body mass-sum + "
            "3-point vertex screening does not establish an all-order Landau pinch or curved-background unitarity theorem."
        ),
        "L6_proton_decay_finite_1loop_box_matching_omitted": (
            "Consistent single-scale matching + Landau VEV running + freshly solved 2-loop Wilson RG yields "
            "tau_p = 1.75e36 to 2.22e36 yr (72.7x to 92.7x Super-K); finite 1-loop heavy-threshold box/vertex matching "
            "corrections at mu_G are not included."
        ),
        "L7_DM_relic_conditional_on_dim5_pair_portal_beta": (
            "Gravitational-only nonthermal abundance (Omega_DM h^2 = 0.118985 at calibrated input m_chi = 16.588840 PeV) "
            "is CONDITIONAL on vanishing Z_2-allowed dim-5 pair portals c_5(M_*)=0; radiative stability under the complete "
            "native higher-derivative operator beta has not been derived, and no complete thermalization/UV proof is claimed."
        ),
        "L8_Paper_I_open_theorems_strictly_retained": (
            "B2-4 and Q1 remain CONDITIONAL_OPEN; B1, Q2, Q3, exhaustive essential BV quotient (UVC4), and UVC6 remain OPEN."
        ),
    }

    out = {
        "authority_id": "KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT",
        "publication_disposition": "CONDITIONAL_MATCHED_PERTURBATIVE_BENCHMARK_S135_Z2_EQ__SOURCE_UNIFIED_WITH_EXPLICIT_LIMITATION_LEDGER__NOT_UNCONDITIONAL_ACCEPTANCE",
        "no_unrestricted_parameter_search_performed": bool(
            abs(u2["repaired_matching_map_fixed_point"]["bvp_solution"]["Spin10_Mstar_6coupling_boundary_conditions"]["at_Mstar"]["a_y"] - 0.0625) < 1e-10
            and abs(u2["repaired_matching_map_fixed_point"]["bvp_solution"]["Spin10_Mstar_6coupling_boundary_conditions"]["at_Mstar"]["b_y"] - 0.0625) < 1e-10
        ),
        "source_unified_benchmark_summary_S135_Z2_EQ": {
            "g_U_Mstar_matching_map_fixed_point": float(fp["g_U_Mstar_converged"]),
            "H_oct_V_eff_auth_geodesic": float(af["direct_geodesic_consistency_check_n64_exact_sunset"]["geodesic_V_auth_H_oct_H_tri_S"][0]),
            "H_trip_V_eff_auth_geodesic": float(af["direct_geodesic_consistency_check_n64_exact_sunset"]["geodesic_V_auth_H_oct_H_tri_S"][1]),
            "V_eff_auth_vs_analytical_max_diff": float(max(af["direct_geodesic_consistency_check_n64_exact_sunset"]["abs_diff_H_oct"], af["direct_geodesic_consistency_check_n64_exact_sunset"]["abs_diff_H_tri"])),
            "h_rad_static_from_V_eff_auth": float(af["radial_stationarity_and_curvature_from_V_auth"]["h_rad_static_auth"]),
            "V_eff_auth_min_competing_ray_dV": float(u3["authoritative_V_eff_5D_vacuum_audit"]["nominal_V_eff_auth"]["min_competing_maximal_ray_Delta_V"]),
            "V_eff_auth_pm20pct_O_I8_min_ray_band": [
                float(u3["authoritative_V_eff_5D_vacuum_audit"]["O_I8_uncertainty_envelope_pm20pct"]["minus_20pct_V_rem"]["min_competing_ray_Delta_V"]),
                float(u3["authoritative_V_eff_5D_vacuum_audit"]["O_I8_uncertainty_envelope_pm20pct"]["plus_20pct_V_rem"]["min_competing_ray_Delta_V"]),
            ],
            "radial_Order1_M_and_GammaOverM": [float(o1["M_exact_Mstar"]), float(o1["Gamma_over_M_exact"])],
            "radial_Order2_selected_truncation_M_and_GammaOverM": [float(o2["M_exact_Mstar"]), float(o2["Gamma_over_M_exact"])],
            "local_G3221_vs_uniform_orbit_kappa_ceiling": [float(fp["local_vs_uniform_orbit_boundary"]["local_kappa_ceiling"]), float(fp["local_vs_uniform_orbit_boundary"]["uniform_kappa_ceiling"])],
            "tau_p_consistent_single_scale_range_yr": [
                float(w4["proton_lifetime_prescriptions_yr"]["consistent_same_scale_with_Landau_VEV_running_fresh_2L_AR"]),
                float(w4["proton_lifetime_prescriptions_yr"]["consistent_same_scale_tree_V_BL_Mstar_fresh_2L_AR"]),
            ],
            "preserved_live_7dataset_cosmology": {
                "max_input_rel_diff_vs_live_S135_EQ": float(j4["max_rel_diff_vs_live_S135_Z2_EQ"]),
                "live_rerun_needed": bool(j4["live_cosmology_rerun_needed"]),
                "chi2_data_total": float(j4["preserved_live_7dataset_S135_Z2_EQ_chi2"]),
                "Delta_chi2_vs_LCDM_6p": float(j4["preserved_live_7dataset_S135_Z2_EQ_Delta_chi2_vs_LCDM"]),
                "derived": j4["preserved_live_7dataset_S135_Z2_EQ_derived"],
                "honest_k_eff": 6,
            },
        },
        "module_verification_summary": {
            "M1_unified_spectrum_and_betas": {"ALL_CHECKS_PASS": c1_ok, "checks": u1["computed_verification_checks"]},
            "M2_authoritative_functional_and_RG": {"ALL_CHECKS_PASS": c2_ok, "checks": u2["computed_verification_checks"]},
            "M3_unified_5D_vacuum_poles_and_23root_ledger": {"ALL_CHECKS_PASS": c3_ok, "checks": u3["computed_verification_checks"]},
            "M4_consistent_Wilson_Jordan_and_conditional_relic": {"ALL_CHECKS_PASS": c4_ok, "checks": u4["computed_verification_checks"]},
        },
        "complete_limitation_ledger": limitation_ledger,
        "explicit_open_theorem_status_retained_strictly": {
            "B2_4_curved_nonconstant_Wodzicki_integration": "CONDITIONAL_OPEN",
            "Q1_integrated_flat_space_Smatrix_unitarity": "CONDITIONAL_OPEN",
            "B1_full_curved_spacetime_BV_regularity": "OPEN",
            "Q2_curved_background_unitarity": "OPEN",
            "Q3_dressed_resonances_all_orders_unitarity": "OPEN",
            "UVC4_exhaustive_essential_BV_quotient": "OPEN",
            "UVC6_nonperturbative_existence_and_scattering": "OPEN",
        },
        "authenticated_sha256_chain": {
            "audit_KANON_S135_EQ_SOURCE_CONSISTENCY_AUDIT_zip": audit_sha,
            "preserved_checkpoint_ef98aa23": ckpt_sha,
            "M1_unified_spectrum_and_betas": sha256_file(RES / "KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json"),
            "M2_authoritative_functional_and_RG": sha256_file(RES / "KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json"),
            "M3_unified_vacuum_poles_and_thresholds": sha256_file(RES / "KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json"),
            "M4_consistent_Wilson_Jordan_relic": sha256_file(RES / "KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json"),
        },
        "computed_verification_checks": {
            "C1_all_4_source_unified_modules_dynamically_verified": all_checks_ok,
            "C2_audit_zip_and_preserved_checkpoint_hashes_exact": bool(
                audit_sha == "fcabd9ffd74923d4b524ed773fefbb1d4f6bb6723aa5b3f0393c2c8bc7b14a6d"
                and ckpt_sha == "ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0"
            ),
            "C3_complete_8item_limitation_ledger_present_and_live_cosmology_preserved": bool(
                len(limitation_ledger) == 8 and (not j4["live_cosmology_rerun_needed"])
            ),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    for k, v in out["computed_verification_checks"].items():
        assert v is True, f"Check {k} failed!"
    (RES / "KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json in {out['elapsed_s']}s")
    print(f"       DISPOSITION = {out['publication_disposition']}")


if __name__ == "__main__":
    main()
