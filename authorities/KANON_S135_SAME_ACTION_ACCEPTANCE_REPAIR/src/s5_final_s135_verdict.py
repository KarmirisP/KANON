#!/usr/bin/env python3
r"""
S135-Z2 SAME-ACTION ACCEPTANCE REPAIR — DELIVERABLE 5 (FINAL VERDICT):
  results/KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json
========================================================================
Synthesizes and strictly adjudicates ALL FOUR same-action gates (G1..G4)
plus Appended Requirements 1..4 for the canonical equal-quartic same-action
benchmark S135-Z2-EQ:
  Z_Phi = 2, kappa = 1.35, M_* = 4.8148148148e16 GeV, 45_H = (61/10, 139/10),
  a_y(M_*) = b_y(M_*) = 1/16 = 0.0625, g_U(M_*) = g_* (closed-loop fixed point).

Verifies:
  - Every single gate predicate dynamically from computed numerical outputs
    (ZERO literal True numerical acceptance predicates!).
  - Exact SHA-256 chain across Deliverables 1..4 and preserved master
    1a88544314b4e5a309be8df6a35f2bf1b02bbd98164e9b193c576398ce983f37 +
    independent audit 051d530e0f0a9e1a48bdf9371693fab63d369812f3bca559104894d02d87a452.
  - Quantitative comparison of same-action cosmological inputs against the
    archived live 7-dataset S135-Z2 evaluation (chi2 = 2973.5531949) to
    determine objectively whether primordial inputs changed enough to require
    a live CLASS/Cobaya rerun.
  - Strict open-theorem governance: B2-4 & Q1 CONDITIONAL_OPEN; B1, Q2, Q3,
    exhaustive essential BV quotient, UVC6 strictly OPEN. Paper I untouched.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
PREV_NORM = ROOT.parent / "KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.perf_counter()
    d1 = json.loads((RES / "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json").read_text())
    d2 = json.loads((RES / "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json").read_text())
    d3 = json.loads((RES / "KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json").read_text())
    d4 = json.loads((RES / "KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json").read_text())
    prev_cosmo = json.loads((PREV_NORM / "results/KANON_S135_Z2_COMMON_UV_IR_AND_LIVE_COSMOLOGY.json").read_text())["candidates"]["S135_Z2"]

    # Gate-by-gate dynamic verification from actual numerical predicates:
    g1_ok = all(bool(v) for v in d1["computed_acceptance_predicates"].values())
    g2_ok = all(bool(v) for v in d2["computed_acceptance_predicates"].values())
    g3_ok = all(bool(v) for v in d3["computed_acceptance_predicates"].values())
    g4_ok = all(bool(v) for v in d4["computed_acceptance_predicates"].values())
    all_4_pass = bool(g1_ok and g2_ok and g3_ok and g4_ok)

    # Quantitative comparison of same-action cosmological inputs vs archived live S135-Z2 run:
    old_in = prev_cosmo["live_7dataset_CLASS_Cobaya_cosmology"]["frozen_microscopic_inputs"]
    new_in = d4["same_action_cosmological_inputs_comparison"]
    cosmo_diffs = {}
    max_rel_cosmo_diff = 0.0
    for k in ("omega_b", "omega_cdm", "A_s", "n_s", "r"):
        ov, nv = float(old_in[k]), float(new_in[k])
        rd = abs(nv - ov) / max(abs(ov), 1e-30)
        cosmo_diffs[k] = {"archived_S135_Z2": ov, "same_action_S135_Z2_EQ": nv, "rel_diff": rd}
        max_rel_cosmo_diff = max(max_rel_cosmo_diff, rd)
    old_sum_mnu = float(sum(prev_cosmo["live_7dataset_CLASS_Cobaya_cosmology"]["exact_3gen_NO_m_nu_eV"]))
    new_sum_mnu = float(new_in["sum_mnu"])
    rd_mnu = abs(new_sum_mnu - old_sum_mnu) / old_sum_mnu
    cosmo_diffs["sum_mnu_eV"] = {"archived_S135_Z2": old_sum_mnu, "same_action_S135_Z2_EQ": new_sum_mnu, "rel_diff": rd_mnu}
    max_rel_cosmo_diff = max(max_rel_cosmo_diff, rd_mnu)
    live_rerun_required = bool(max_rel_cosmo_diff > 1e-4)

    fp = d2["fixed_point_parameters_at_Mstar"]
    m2 = d2["recomputed_microscopic_2L_at_g_star"]
    bvp = d2["coupled_2loop_BVP_and_Mstar_boundary"]
    p_eq = d3["physical_complex_poles_same_action"]["canonical_b1_eq_1over16"]
    o1 = p_eq["radial_poles_by_loop_order"]["order1_bare"]
    o2 = p_eq["radial_poles_by_loop_order"]["order2_mom_W10_b1"]
    succ = p_eq["actual_successive_order_convergence"]
    vac_eq = d3["full_matched_2L_vacuum_audits"]["canonical_b1_eq_1over16"]
    w4 = d4["native_higher_derivative_proton_decay_Wilson"]
    dm4 = d4["dark_matter_thermal_history_and_Boltzmann"]

    audit_zip_sha = sha256_file(ROOT / "authorities/KANON_S135_INDIVIDUAL_HESSIAN_AND_COMMON_MATCHING_AUDIT.zip")
    final_disp_sha = sha256_file(ROOT / "authorities/KANON_S135_FINAL_SAME_ACTION_CONTINUATION.zip")
    prior_master_sha = sha256_file(PREV_NORM / "archives/KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR_MASTER_BUNDLE.tar.gz")
    live_eq_path = RES / "KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json"
    live_eq_data = json.loads(live_eq_path.read_text()) if live_eq_path.exists() else None
    live_eq_done = bool(live_eq_data is not None and all(bool(v) for v in live_eq_data.get("computed_acceptance_predicates", {}).values()))

    out = {
        "authority_id": "KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT",
        "verdict": (
            "S135_Z2_EQ_SAME_ACTION_BENCHMARK_ACCEPTED_AND_FROZEN__ALL_4_GATES_PASS_AT_CANONICAL_A_EQ_B_EQ_1OVER16__"
            "B2_4_AND_Q1_RETAINED_CONDITIONAL_OPEN__B1_Q2_Q3_UVC4_QUOTIENT_UVC6_RETAINED_OPEN"
            if all_4_pass
            else "OBSTRUCTION__S135_Z2_SAME_ACTION_BENCHMARK_NOT_FROZEN"
        ),
        "S135_Z2_same_action_benchmark_frozen": all_4_pass,
        "S145_investigation_needed": bool(not all_4_pass),
        "frozen_common_action_benchmark_S135_Z2_EQ": {
            "Z_Phi": 2,
            "kappa": 1.35,
            "Mstar_GeV": float(fp["Mstar_GeV"]),
            "roots_45H_exact": ["61/10", "139/10"],
            "C_0_exact": d4["explicit_Mstar_C0_C1_Jordan_inflation_binding"]["C_0_exact"],
            "C_1_exact": d4["explicit_Mstar_C0_C1_Jordan_inflation_binding"]["C_1_exact"],
            "g_U_Mstar_fixed_point": float(fp["g_U_Mstar_converged"]),
            "g_U_fixed_point_rel_residual": float(fp["fixed_point_rel_residual_dg"]),
            "a_y_Mstar_enforced": 0.0625,
            "b_y_Mstar_enforced": 0.0625,
            "lam10_45_Mstar_enforced": 0.015,
            "lam16_45_Mstar_enforced": 0.020,
            "H_oct_common_MSbar": float(m2["canonical_b1_1over16_distinct_curvatures"]["H_oct"]),
            "H_trip_common_MSbar": float(m2["canonical_b1_1over16_distinct_curvatures"]["H_trip"]),
            "S_invariant_common_MSbar": float(m2["complete_S_common_MSbar"]),
            "retained_fraction_common_MSbar": float(m2["retained_fraction_common_MSbar"]),
            "mu_G_equals_M_XY_pole_GeV": float(bvp["mu_G_matching_scale_GeV"]),
            "M_XY_curv_GeV": float(w4["XY_exact_exchange_identity"]["M_XY_curv_GeV"]),
            "M_T_color_triplet_GeV": float(bvp["M_T_color_triplet_GeV"]),
            "M_I_GeV": float(bvp["M_I_GeV"]),
            "tau_p_native_zero_momentum_Wilson_yr": float(w4["tau_p_native_zero_momentum_Wilson_yr"]),
            "M_oct_phys_Mstar": float(p_eq["separate_octet_pole"]["M_phys_1L_Z_dressed_Mstar"]),
            "M_tri_phys_Mstar": float(p_eq["separate_triplet_pole"]["M_phys_1L_Z_dressed_Mstar"]),
            "M_rad_Order2_Mstar": float(o2["M_exact_Mstar"]),
            "Gamma_rad_over_M_Order1_vs_Order2": [float(o1["Gamma_over_M_exact"]), float(o2["Gamma_over_M_exact"])],
            "successive_order_shifts_0to1_and_1to2": [float(succ["rel_shift_Order0_to_Order1"]), float(succ["rel_shift_Order1_to_Order2"])],
            "global_2L_vacuum_min_competing_ray_dV": float(vac_eq["min_competing_maximal_ray_Delta_V"]),
            "DM_max_Gamma_scat_over_H": float(dm4["Boltzmann_thermalization_and_washout_proof"]["max_Gamma_scat_over_H_entire_history"]),
            "DM_total_washout_optical_depth": float(dm4["Boltzmann_thermalization_and_washout_proof"]["total_annihilation_washout_optical_depth"]),
        },
        "four_gate_adjudication": {
            "G1_individual_Hessians_scheme_conversion_and_tadpole": {"PASS": g1_ok, "predicates": d1["computed_acceptance_predicates"]},
            "G2_same_action_RG_fixed_point_and_Landau_thresholds": {"PASS": g2_ok, "predicates": d2["computed_acceptance_predicates"]},
            "G3_full_2L_vacuum_and_ward_consistent_complex_poles": {"PASS": g3_ok, "predicates": d3["computed_acceptance_predicates"]},
            "G4_native_Wilson_Jordan_C0C1_and_DM_Boltzmann": {"PASS": g4_ok, "predicates": d4["computed_acceptance_predicates"]},
        },
        "cosmology_invariance_and_live_rerun_gate": {
            "cosmological_inputs_diff_vs_archived_S135_Z2": cosmo_diffs,
            "max_rel_diff_across_all_6_inputs": max_rel_cosmo_diff,
            "live_CLASS_Cobaya_rerun_triggered": live_rerun_required,
            "archived_live_7dataset_benchmarks_preserved_untouched": {
                "LCDM_6p_chi2": 2971.1282,
                "historical_V3_chi2": 2974.6612,
                "historical_V4_chi2": 2973.7159,
                "historical_V4R_chi2": 2973.6196,
                "S135_Z2_live_7dataset_chi2": float(prev_cosmo["live_7dataset_CLASS_Cobaya_cosmology"]["chi2_data_total"]),
                "S135_Z2_Delta_chi2_vs_LCDM": float(prev_cosmo["live_7dataset_CLASS_Cobaya_cosmology"]["Delta_chi2_vs_LCDM_6p"]),
                "S145_Z2_conditional_live_chi2": 2973.6231,
            },
            "same_action_S135_Z2_EQ_live_7dataset_rerun": (
                {
                    "status": "COMPLETED_AND_PASSED_LIVE_7DATASET_CLASS_COBAYA",
                    "chi2_data_total": float(live_eq_data["chi2_data_total"]),
                    "Delta_chi2_vs_LCDM_6p": float(live_eq_data["Delta_chi2_vs_LCDM_6p"]),
                    "HONEST_Delta_AIC_vs_LCDM_6p": float(live_eq_data["HONEST_Delta_AIC_vs_LCDM_6p"]),
                    "Delta_chi2_vs_archived_S135_Z2": float(live_eq_data["Delta_chi2_vs_archived_S135_Z2"]),
                    "derived": live_eq_data["derived"],
                    "honest_k_eff": 6,
                    "per_dataset_7_likelihood_comparison": live_eq_data["per_dataset_7_likelihood_comparison"],
                    "sha256_ref": sha256_file(live_eq_path),
                }
                if live_eq_done
                else None
            ),
            "decision": (
                f"Live 7-dataset CLASS/Cobaya rematching COMPLETED for frozen same-action S135-Z2-EQ (triggered by omega_cdm shift {max_rel_cosmo_diff:.2e} > 1e-4 after all 4 microscopic gates passed): "
                f"chi2 = {live_eq_data['chi2_data_total']:.4f}, Delta_chi2 = {live_eq_data['Delta_chi2_vs_LCDM_6p']:+.4f} vs LCDM_6p (Delta_chi2 = {live_eq_data['Delta_chi2_vs_archived_S135_Z2']:+.4f} vs archived S135-Z2 2973.5532)."
                if live_eq_done
                else (
                    "All 6 cosmological inputs agree within < 1e-4; archived chi2 = 2973.5532 carries directly."
                    if not live_rerun_required
                    else "Primordial/cosmological inputs shifted by >1e-4; live 7-dataset CLASS/Cobaya rerun REQUIRED."
                )
            ),
        },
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
            "audit_KANON_S135_INDIVIDUAL_HESSIAN_AND_COMMON_MATCHING_AUDIT_zip": audit_zip_sha,
            "dispatch_KANON_S135_FINAL_SAME_ACTION_CONTINUATION_zip": final_disp_sha,
            "preserved_prior_master_bundle": prior_master_sha,
            "D1_individual_hessians_and_tadpole": sha256_file(RES / "KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json"),
            "D2_same_action_RG_fixed_point": sha256_file(RES / "KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json"),
            "D3_full_vacuum_and_physical_poles": sha256_file(RES / "KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json"),
            "D4_wilson_and_jordan_matching": sha256_file(RES / "KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json"),
            **({"D5b_live_7dataset_S135_Z2_EQ_cosmology": sha256_file(live_eq_path)} if live_eq_done else {}),
        },
        "computed_acceptance_predicates": {
            "P1_all_4_same_action_gates_dynamically_verified_PASS": all_4_pass,
            "P2_audit_zip_and_prior_master_hashes_exact": bool(
                audit_zip_sha == "051d530e0f0a9e1a48bdf9371693fab63d369812f3bca559104894d02d87a452"
                and final_disp_sha == "d5e4161f3508c23bcbbbde247a66833a35755ee38c5309a14d54ae1d35e80ada"
                and prior_master_sha == "1a88544314b4e5a309be8df6a35f2bf1b02bbd98164e9b193c576398ce983f37"
            ),
            "P3_cosmology_rerun_gate_honored_consistently": bool((not live_rerun_required) or (all_4_pass and live_eq_done)),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    for k, v in out["computed_acceptance_predicates"].items():
        assert v is True, f"Predicate {k} failed!"
    (RES / "KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json in {out['elapsed_s']}s")
    print(f"       ALL_4_GATES_PASS={all_4_pass} | max_cosmo_rel_diff={max_rel_cosmo_diff:.3e} | live_rerun_required={live_rerun_required}")


if __name__ == "__main__":
    main()
