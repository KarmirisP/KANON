#!/usr/bin/env python3
"""
KANON Paper III — Phase 5: Programmatic Pre-Registered Empirical Verdict & Limitation Ledger
============================================================================================
Evaluates the locked pre-registration criteria (PAPER3_PREREGISTRATION.json) against:
  - Phase 1A bounded microscopic audit
  - CB7 minimal native radiative stability repair
  - Phase 3A SPARC 131-galaxy matched regression (Class 1 Historical)
  - Phases 3B-3E External Validation Suite (Class 2 External: LITTLE THINGS 17, GHASP 44,
    MW dSphs 8+4, Newman+13 5+2 clusters, Newman+15 10 groups)
  - Phase 4 Native Mixed Dark Matter Cosmology (CLASS v3.2.3 ETHOS + Live 7-dataset Cobaya)

Zero post-hoc threshold adjustment. Emits results/P5_FINAL_EMPIRICAL_VERDICT.json.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"

LOCKED_PREREG_SHA256 = "e1d9fdb99cedb1a5fed33db0d1c37eded7f5158e751625fcd61f807522b18aa4"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    prereg_path = ROOT / "PAPER3_PREREGISTRATION.json"
    prereg_sha = sha256_file(prereg_path)
    assert prereg_sha == LOCKED_PREREG_SHA256, f"Pre-registration hash mismatch: {prereg_sha} != {LOCKED_PREREG_SHA256}"

    prereg = json.loads(prereg_path.read_text())
    p1a = json.loads((RES / "P1A_BOUNDED_MICROSCOPIC_AUDIT.json").read_text())
    cb7 = json.loads((RES / "CB7_MINIMAL_RADIATIVE_STABILITY_REPAIR.json").read_text())
    p3a = json.loads((RES / "P3A_SPARC_131_MATCHED_REGRESSION.json").read_text())
    p3be = json.loads((RES / "P3B_E_EXTERNAL_VALIDATION_SUITE.json").read_text())
    p4 = json.loads((RES / "P4_NATIVE_MIXED_DM_COSMOLOGY.json").read_text())

    # 1. Failure-rate & numerical certification table across ALL datasets (zero silent exclusion!)
    sp_a_80 = p3a["Protocol_A_summary"]["CB80_circ"]
    sp_b_80 = p3a["Protocol_B_summary"]["CB80_circ"]
    lt_80 = p3be["LITTLE_THINGS_17_summary"]["CB80_circ"]
    lt_cdm = p3be["LITTLE_THINGS_17_summary"]["CDM"]
    lt_100 = p3be["LITTLE_THINGS_17_summary"]["CB100_circ"]
    lt_boot = p3be["LITTLE_THINGS_CB80_vs_CDM_bootstrap"]

    gh_80 = p3be["GHASP_47_summary"]["CB80_circ"]
    gh_cdm = p3be["GHASP_47_summary"]["CDM"]
    gh_g04 = p3be["GHASP_47_summary"]["CB80_Gnedin04"]
    gh_boot = p3be["GHASP_CB80_vs_CDM_bootstrap"]

    # GHASP matched certified-only subset (transparent secondary diagnostic, never hiding unexcluded sum!)
    gh_cdm_map = {r["galaxy"]: r for r in p3be["GHASP_per_galaxy"]["CDM"]}
    gh_80_rows = p3be["GHASP_per_galaxy"]["CB80_circ"]
    gh_80_cert = [r for r in gh_80_rows if r["num_certified"]]
    gh_80_fail = [r["galaxy"] for r in gh_80_rows if not r["num_certified"]]
    gh_80_cert_sum = sum(r["chi2_data"] for r in gh_80_cert)
    gh_cdm_cert_sum = sum(gh_cdm_map[r["galaxy"]]["chi2_data"] for r in gh_80_cert)
    gh_80_cert_delta = gh_80_cert_sum - gh_cdm_cert_sum

    gh_g04_rows = p3be["GHASP_per_galaxy"]["CB80_Gnedin04"]
    gh_g04_cert = [r for r in gh_g04_rows if r["num_certified"]]
    gh_g04_cert_delta = sum(r["chi2_data"] for r in gh_g04_cert) - sum(gh_cdm_map[r["galaxy"]]["chi2_data"] for r in gh_g04_cert)

    # MW dSphs
    dsph_ext_cdm = p3be["MW_dSphs_results"]["external_disjoint"]["CDM"]
    dsph_ext_80 = p3be["MW_dSphs_results"]["external_disjoint"]["CB80_circ"]
    dsph_k17_cdm = p3be["MW_dSphs_results"]["historical_K17"]["CDM"]
    dsph_k17_80 = p3be["MW_dSphs_results"]["historical_K17"]["CB80_circ"]

    # Clusters & Groups
    c13_cdm = p3be["Newman2013_clusters_and_Newman2015_groups"]["Newman2013_clusters"]["CDM"]
    c13_80 = p3be["Newman2013_clusters_and_Newman2015_groups"]["Newman2013_clusters"]["CB80_circ"]
    g15_cdm = p3be["Newman2013_clusters_and_Newman2015_groups"]["Newman2015_groups"]["CDM"]
    g15_80 = p3be["Newman2013_clusters_and_Newman2015_groups"]["Newman2015_groups"]["CB80_circ"]

    # Cosmology (Phase 4)
    live_cosmo = p4["live_7dataset_Cobaya_comparison"]
    cosmo_dchi2_fwd = float(live_cosmo["Delta_chi2_CB80_fwd_vs_Paper2"])
    cosmo_dchi2_refit = float(live_cosmo["Delta_chi2_CB80_refit_vs_Paper2"])
    cosmo_dchi2_matched = float(live_cosmo["Delta_chi2_CB80_matchedDM_vs_Paper2"])

    failure_rates = {
        "SPARC_Protocol_A_CB80_circ": {"failed": sp_a_80["n_failed"], "total": sp_a_80["n_galaxies"], "rate": sp_a_80["n_failed"] / sp_a_80["n_galaxies"]},
        "SPARC_Protocol_B_CB80_circ": {"failed": sp_b_80["n_failed"], "total": sp_b_80["n_galaxies"], "rate": sp_b_80["n_failed"] / sp_b_80["n_galaxies"]},
        "LITTLE_THINGS_17_CB80_circ": {"failed": lt_80["n_failed"], "total": lt_80["n_objects"], "rate": lt_80["n_failed"] / lt_80["n_objects"]},
        "GHASP_44_CB80_circ": {"failed": gh_80["n_failed"], "total": gh_80["n_objects"], "rate": gh_80["n_failed"] / gh_80["n_objects"], "failed_objects": gh_80_fail},
        "MW_dSphs_8_ext_CB80_circ": {"failed": 0, "total": 8, "rate": 0.0},
        "Newman13_5_disjoint_CB80_circ": {"failed": 0, "total": 5, "rate": 0.0},
        "Newman15_10_groups_CB80_circ": {"failed": 0, "total": 10, "rate": 0.0},
    }
    max_failure_rate = max(v["rate"] for v in failure_rates.values())

    # 2. Evaluate locked pre-registered predicates strictly!
    predicates = {
        "P5_1_solver_failure_rate_le_10pct_all_datasets": (max_failure_rate <= 0.10),
        "P5_2_LT17_majority_improved_gt_60pct_and_median_negative": (lt_boot["fraction_improved"] > 0.60 and lt_boot["median_Delta_chi2"] < 0.0),
        "P5_3_LT17_total_Delta_chi2_data_lt_minus20": (lt_boot["Delta_chi2_data_CB80_minus_CDM"] < -20.0),
        "P5_4_GHASP44_unexcluded_delta_per_gal_le_plus2": ((gh_80["sum_chi2_data"] - gh_cdm["sum_chi2_data"]) / gh_80["n_objects"] <= 2.0),
        "P5_5_GHASP42_certified_delta_per_gal_le_plus2": (gh_80_cert_delta / len(gh_80_cert) <= 2.0),
        "P5_6_Newman15_groups_within_3sigma_of_CDM": (abs(g15_80["sum_chi2_gamma"] - g15_cdm["sum_chi2_gamma"]) < 9.0 and g15_80["sum_chi2_gamma"] < 25.0),
        "P5_7_Newman13_clusters_no_worse_than_CDM_upper_bound": (c13_80["disjoint_sum_chi2_beta"] <= c13_cdm["disjoint_sum_chi2_beta"] + 9.0),
        "P5_8_Newman13_clusters_shallow_beta_resolved": (c13_80["disjoint_sum_chi2_beta"] < 15.0),
        "P5_9_dSph_inner_halo_no_tension_without_tides": (dsph_k17_80["inner_halo_tidal_chi2"] < 9.0 and dsph_ext_80["inner_halo_tidal_chi2"] < 20.0),
        "P5_10_native_mixed_DM_cosmology_refit_within_5_of_Paper2": (cosmo_dchi2_refit <= 5.0),
        "P5_10b_native_mixed_DM_cosmology_not_ruled_out_3sigma_lt_9": (cosmo_dchi2_refit <= 9.0),
        "P5_10c_native_mixed_DM_cosmology_matched_omDM_within_5": (cosmo_dchi2_matched <= 5.0),
        "P5_11_native_CLASS_ETHOS_6_limit_checks_pass": all(p4["checks"].values()),
    }

    # Strict decision tree per PAPER3_PREREGISTRATION.json (lines 190-193):
    if not (predicates["P5_1_solver_failure_rate_le_10pct_all_datasets"] and predicates["P5_11_native_CLASS_ETHOS_6_limit_checks_pass"]):
        verdict = "VALIDATION_INCOMPLETE"
    elif (not predicates["P5_10b_native_mixed_DM_cosmology_not_ruled_out_3sigma_lt_9"]) or (not predicates["P5_6_Newman15_groups_within_3sigma_of_CDM"]) or (not predicates["P5_7_Newman13_clusters_no_worse_than_CDM_upper_bound"]) or ((not predicates["P5_2_LT17_majority_improved_gt_60pct_and_median_negative"]) and (not predicates["P5_3_LT17_total_Delta_chi2_data_lt_minus20"])):
        verdict = "CONDITIONAL_EFT_EMPIRICALLY_DISFAVORED"
    elif (predicates["P5_2_LT17_majority_improved_gt_60pct_and_median_negative"]
          and predicates["P5_3_LT17_total_Delta_chi2_data_lt_minus20"]
          and predicates["P5_4_GHASP44_unexcluded_delta_per_gal_le_plus2"]
          and predicates["P5_6_Newman15_groups_within_3sigma_of_CDM"]
          and predicates["P5_7_Newman13_clusters_no_worse_than_CDM_upper_bound"]
          and predicates["P5_8_Newman13_clusters_shallow_beta_resolved"]
          and predicates["P5_9_dSph_inner_halo_no_tension_without_tides"]
          and predicates["P5_10_native_mixed_DM_cosmology_refit_within_5_of_Paper2"]):
        verdict = "CONDITIONAL_EFT_SUPPORTED_BY_EXTERNAL_VALIDATION"
    else:
        verdict = "CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS"

    # 3. Unified Limitation Ledger (CB6-L1..L10 + CB7 + Empirical + Cosmological)
    limitation_ledger = {
        "microscopic_and_UV_limitations_from_CB6_and_CB7": [
            f"{x['id']} ({x['category']}): {x['summary']}" for x in p1a["preserved_CB6_limitations_L1_to_L10"]
        ] + [
            "CB7-L1: Sector-dependent higher-derivative fermion scale M_HD,D = (1-2)e14 GeV removes the Yukawa-loop naturalness obstruction on the heavy scalar parents Sigma_{1,2} (off-diagonal sensitivity 0.056-0.223), but does NOT resolve the 1-loop gravitational diagonal threshold (~283 M_1^2 at fixed M_*) or the UV U(1)_X -> Z_10 symmetry-breaking portal Lambda_{X12} Sigma_1^dagger Sigma_2 |Phi_X|^2 (ceiling 5.52e-10 at V_X = M_*).",
            "CB7-L2: CB6C's archived absorptive self-energy normalization was exactly 2x the native left-Weyl optical-theorem amplitude and contained a non-covariant conjugate outer-product ordering in the basis transform; both are reconciled and corrected in CB7 without altering CB6B's continuous reheating or CB6D's halo physics.",
            "CB7-L3: The light Dirac dark-radiation fermion f requires a small Dirac mass protection / non-gravitational suppression, and dark-sector bound-state formation (Sommerfeld-enhanced darkonium) and exact relativistic Boltzmann washout remain future refinements.",
        ],
        "empirical_and_astrophysical_limitations": [
            "EMP-L1 (Deeply Cored Dwarfs vs 20% CDM Cusp): On Class 2 LITTLE THINGS (17 disjoint dwarfs, 17/17 certified), frozen CB80 improves 12/17 (70.6%) galaxies (median Delta chi2 = -3.50, median chi2_data halved from 12.06 to 6.92, concentration prior reduced by -43.3), yet total Delta chi2_data = +81.0 (95% CI [-352.5, +755.7]) because two deeply cored, finely sampled dwarfs (DDO_50: +258.4; IC_1613: +56.4) disfavor CB80's residual 20% collisionless PeV CDM inner cusp relative to pure 100% SIDM (CB100 = 500.3, Delta = -283.7 vs CDM).",
            "EMP-L2 (Compact-Bulge Spiral Solver Failures): On Class 2 GHASP (44 disjoint massive spirals), CB80 improves 26/44 (59.1%, median Delta chi2 = -3.09) and beats CDM by Delta chi2_data = -173.2 across the 42/44 numerically certified spirals (-225.4 under Gnedin04), but 2/44 (4.5%) ultra-compact-bulge early-type Sa spirals (UGC07021, UGC11670; r_e ~ 0.35 kpc) fail 1D hydrostatic solver initialization (status=2), driving the raw unexcluded sum to +1033.7.",
            "EMP-L3 (Dense Inner-Halo MW dSphs & Tidal Core Collapse): Isolated 10-Gyr CB80 matches outer-halo weak-tides MW dSphs (Carina, Fornax, UMa I, CVn I) and softens pure-SIDM CB100 tension, but underpredicts dense inner-halo systems (Draco, Sculptor, Ursa Minor) because isolated hydrostatic evolution omits Milky Way tidal stripping and tidally accelerated gravothermal core collapse.",
            "EMP-L4 (Cluster Inner DM Slopes): Velocity-suppressed CB80 satisfies Newman+2013 cluster upper bounds (<beta_DM> = 1.061 vs CDM 1.084, Delta chi2 = -2.35) and Newman+2015 group lenses (chi2 = 5.65 vs CDM 5.23), but neither CDM nor velocity-suppressed CB80 explains Newman+2013's shallow inner cluster DM slope (<beta_DM> = 0.518) without baryonic/BCG/AGN feedback.",
            "EMP-L5 (No Blinded Catalogs Claimed): All external catalogs (LITTLE THINGS, GHASP, McConnachie+12/Battaglia+22 dSphs, Newman+13/15) are public published catalogs classified honestly as Class 2 (zero known prior fitting), not Class 3 independently blinded data.",
            "EMP-L6 (Baryonic Feedback & Non-Spherical Hydrodynamics): The CB6D 1D gravothermal fluid solver includes static/adiabatic baryon potentials (tested under both circular-action and Gnedin04 CDM contraction) but omits live supernova feedback, bars, non-circular motions, and 3D triaxiality.",
        ],
        "cosmological_limitations": [
            "COSMO-L1 (Joint Gravity-Matter Threshold Rematching): Adding Spin(10)-singlet dark fields shifts Paper II's gravitational counterterms (C_0, C_1) at O(1e-5) (CB7) and shifts total Omega_DM h^2 from Paper II's 0.118985 to CB80's frozen 0.120000 (+0.85%); full joint Paper I+II+III threshold rematching remains an open obligation.",
            "COSMO-L2 (Small-Scale Non-Linear Structure): Native CLASS ETHOS validates linear CMB/BAO/P(k) (k <= 15 Mpc^-1) and shows zero observable DAO suppression at k <= 10 Mpc^-1 (k_DAO ~ 8.7e3 h/Mpc); sub-galactic non-linear Lyman-alpha and dwarf-satellite mass-function simulations remain future work.",
        ],
    }

    summary = {
        "phase": "PHASE_5_PRE_REGISTERED_EMPIRICAL_VERDICT",
        "preregistration_sha256_verified": prereg_sha,
        "microscopic_CB7_verdict": cb7["definite_verdict"],
        "FINAL_EMPIRICAL_DISPOSITION": verdict,
        "global_parameter_accounting": {
            "microscopic_SIDM_calibrated_params": 3,
            "discrete_fraction_family_choice": 1,
            "total_dark_sector_galactic_params": "3 continuous (m_D, m_V, alpha_D) + 1 discrete branch choice (f_SIDM in {0.75, 0.80, 0.90, 1.00}), all FROZEN before Class 2 external evaluation",
            "per_galaxy_nuisance_parity": "Matched identically across CDM, CB75, CB80, CB90, CB100 in every dataset (gas strictly unscaled).",
        },
        "failure_rate_audit": failure_rates,
        "max_failure_rate": max_failure_rate,
        "pre_registered_predicates": predicates,
        "key_empirical_scoreboard": {
            "Class_1_SPARC_131_Protocol_A": {
                "CDM_data": p3a["Protocol_A_summary"]["CDM"]["sum_chi2_data"],
                "CB75_data": p3a["Protocol_A_summary"]["CB75_circ"]["sum_chi2_data"],
                "CB80_circ_data": sp_a_80["sum_chi2_data"],
                "CB80_Gnedin04_data": p3a["Protocol_A_summary"]["CB80_Gnedin04"]["sum_chi2_data"],
                "CB90_data": p3a["Protocol_A_summary"]["CB90_circ"]["sum_chi2_data"],
                "CB100_data": p3a["Protocol_A_summary"]["CB100_circ"]["sum_chi2_data"],
                "CB80_vs_CDM_bootstrap": p3a["CB80_vs_CDM_bootstrap"]["Protocol_A"],
            },
            "Class_1_SPARC_131_Protocol_B": {
                "CDM_data": p3a["Protocol_B_summary"]["CDM"]["sum_chi2_data"],
                "CB75_data": p3a["Protocol_B_summary"]["CB75_circ"]["sum_chi2_data"],
                "CB80_circ_data": sp_b_80["sum_chi2_data"],
                "CB80_Gnedin04_data": p3a["Protocol_B_summary"]["CB80_Gnedin04"]["sum_chi2_data"],
                "CB90_data": p3a["Protocol_B_summary"]["CB90_circ"]["sum_chi2_data"],
                "CB100_data": p3a["Protocol_B_summary"]["CB100_circ"]["sum_chi2_data"],
                "CB80_vs_CDM_bootstrap": p3a["CB80_vs_CDM_bootstrap"]["Protocol_B"],
            },
            "Class_2_LITTLE_THINGS_17": {
                "CDM_data": lt_cdm["sum_chi2_data"], "CDM_prior": lt_cdm["sum_chi2_prior"], "CDM_median": lt_cdm["median_chi2_data"],
                "CB80_circ_data": lt_80["sum_chi2_data"], "CB80_circ_prior": lt_80["sum_chi2_prior"], "CB80_circ_median": lt_80["median_chi2_data"],
                "CB100_circ_data": lt_100["sum_chi2_data"],
                "CB80_vs_CDM_bootstrap": lt_boot,
            },
            "Class_2_GHASP_44": {
                "CDM_all44_data": gh_cdm["sum_chi2_data"], "CDM_median": gh_cdm["median_chi2_data"],
                "CB80_all44_unexcluded_data": gh_80["sum_chi2_data"], "CB80_median": gh_80["median_chi2_data"],
                "CB80_42_certified_data": gh_80_cert_sum, "CDM_42_matched_data": gh_cdm_cert_sum,
                "CB80_42_certified_Delta_vs_CDM": gh_80_cert_delta,
                "CB80_Gnedin04_40_certified_Delta_vs_CDM": gh_g04_cert_delta,
                "CB80_vs_CDM_bootstrap_all44": gh_boot,
            },
            "Class_2_MW_dSphs_8_disjoint": {
                "CDM_aniso": dsph_ext_cdm["sum_chi2_median_aniso"], "CDM_c_scatter": dsph_ext_cdm["sum_chi2_with_c_scatter"],
                "CB80_circ_aniso": dsph_ext_80["sum_chi2_median_aniso"], "CB80_circ_c_scatter": dsph_ext_80["sum_chi2_with_c_scatter"],
                "CB80_outer_weak": dsph_ext_80["outer_halo_weak_tides_chi2"], "CB80_inner_tidal": dsph_ext_80["inner_halo_tidal_chi2"],
            },
            "Class_1_MW_dSphs_4_K17": {
                "CDM_aniso": dsph_k17_cdm["sum_chi2_median_aniso"],
                "CB80_circ_aniso": dsph_k17_80["sum_chi2_median_aniso"], "CB80_circ_c_scatter": dsph_k17_80["sum_chi2_with_c_scatter"],
                "CB80_outer_weak": dsph_k17_80["outer_halo_weak_tides_chi2"], "CB80_inner_tidal": dsph_k17_80["inner_halo_tidal_chi2"],
            },
            "Class_2_Newman13_5_disjoint_clusters": {
                "obs_mean_beta": c13_80["disjoint_mean_beta_DM_obs"],
                "CDM_mean_beta": c13_cdm["disjoint_mean_beta_DM_pred"], "CDM_chi2_beta": c13_cdm["disjoint_sum_chi2_beta"],
                "CB80_mean_beta": c13_80["disjoint_mean_beta_DM_pred"], "CB80_chi2_beta": c13_80["disjoint_sum_chi2_beta"],
            },
            "Class_2_Newman15_10_disjoint_groups": {
                "obs_mean_gamma": g15_80["mean_gamma_tot_obs"],
                "CDM_mean_gamma": g15_cdm["mean_gamma_tot_pred"], "CDM_chi2_gamma": g15_cdm["sum_chi2_gamma"],
                "CB80_mean_gamma": g15_80["mean_gamma_tot_pred"], "CB80_chi2_gamma": g15_80["sum_chi2_gamma"],
            },
            "Phase_4_Native_Cosmology_7Dataset_Cobaya": {
                "Paper2_repro_chi2": live_cosmo["Paper2_reference_live_repro"]["forward_chi2_data"],
                "CB80_p1_forward_chi2": live_cosmo["CB80_p1_free_streaming"]["forward_chi2_data"],
                "CB80_p1_refit_chi2": live_cosmo["CB80_p1_free_streaming"]["refit_chi2_data"],
                "CB80_p1_matched_omDM_chi2": live_cosmo["CB80_p1_matched_omegaDM_Paper2"]["forward_chi2_data"],
                "Delta_CB80_fwd_vs_Paper2": cosmo_dchi2_fwd,
                "Delta_CB80_refit_vs_Paper2": cosmo_dchi2_refit,
                "Delta_CB80_matchedDM_vs_Paper2": cosmo_dchi2_matched,
                "Delta_CB80_refit_vs_LCDM_6p": live_cosmo["Delta_chi2_CB80_refit_vs_LCDM_6p"],
                "Delta_CB80_p0p80_refit_vs_Paper2": live_cosmo["Delta_chi2_CB80_p0p80_refit_vs_Paper2"],
            },
        },
        "limitation_ledger": limitation_ledger,
    }

    out_path = RES / "P5_FINAL_EMPIRICAL_VERDICT.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n")
    print("=" * 78)
    print(f"PHASE 5 VERDICT: {verdict}")
    print(f"MICROSCOPIC CB7: {cb7['definite_verdict']}")
    print("=" * 78)
    for k, v in predicates.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    print(f"\n[SAVED] {out_path}")


if __name__ == "__main__":
    main()
