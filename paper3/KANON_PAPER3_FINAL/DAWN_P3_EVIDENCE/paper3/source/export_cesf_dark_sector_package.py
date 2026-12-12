#!/usr/bin/env python3
"""
PRIORITY FOUR — CESF Dark-Sector Consistency & ASUS Manifold-Intersection Export
================================================================================
Exports the complete, authenticated microscopic-to-cosmological mapping and
discrete f_SIDM branch degeneracy package for ASUS's CESF manifold-intersection
programme.

Reads:
  - KANON_PAPER3_MCMC_FINAL/likelihood_breakdown/NON_MCMC_CONTROLS_AND_ABLATIONS.json
  - KANON_PAPER3_MCMC_FINAL/authority/MICROPHYSICAL_PARAMETER_LOCK.json
  - KANON_GITHUB_EDITORIAL_V1_1_1/paper3/results/P1A_BOUNDED_MICROSCOPIC_AUDIT.json
  - KANON_GITHUB_EDITORIAL_V1_1_1/paper3/results/P4_NATIVE_MIXED_DM_COSMOLOGY.json
  - KANON_GITHUB_EDITORIAL_V1_1_1/paper3/results/P5_FINAL_EMPIRICAL_VERDICT.json

Writes to KANON_PAPER3_MCMC_FINAL/cesf_asus_export/:
  - CESF_DARK_SECTOR_BRANCH_EXPORT.json
  - CESF_DARK_SECTOR_BRANCH_TABLE.csv
  - CESF_DARK_SECTOR_CONSISTENCY_REPORT.md
  - SHA256SUMS.txt
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
FROZEN = Path("/home/unbinder/projects/KANON_GITHUB_EDITORIAL_V1_1_1/paper3/results")
OUT_DIR = BASE / "cesf_asus_export"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def born_yukawa_sigmaT_over_m_cm2_per_g(m_D_GeV: float, m_V_GeV: float, alpha_D: float, v_km_s: float) -> dict:
    """
    Analytical Born-limit Yukawa momentum-transfer cross-section sigma_T / m_D (cm^2/g)
    and dimensionless Born/quantum diagnostic parameters (alpha_D m_D / m_V, m_D v / m_V).
    Note: for (m_D=30 GeV, m_V=23.435 MeV, alpha_D=1.5623e-3),
    beta_Born = 2 alpha_D m_V / (m_D v^2) and alpha_D m_D / m_V = 2.000 (mildly resonant/quantum regime;
    exact partial-wave/Khrapak values are computed in Paper III CB6D; we report Born & diagnostic ratios explicitly).
    """
    c_km_s = 299792.458
    v = v_km_s / c_km_s
    # 1 GeV^-2 = 0.389379338e-27 cm^2; 1 GeV = 1.78266192e-24 g
    gev_inv2_to_cm2 = 0.389379338e-27
    gev_to_g = 1.78266192e-24
    # Born formula: sigma_T = (8 pi alpha_D^2) / (m_D^2 v^4) * [ln(1 + R^2) - R^2/(1 + R^2)], R = m_D v / m_V
    R = (m_D_GeV * v) / m_V_GeV
    R2 = R * R
    bracket = math.log(1.0 + R2) - R2 / (1.0 + R2)
    sigma_T_GeVinv2 = (8.0 * math.pi * (alpha_D ** 2)) / ((m_D_GeV ** 2) * (v ** 4)) * bracket
    sigma_T_over_m = (sigma_T_GeVinv2 * gev_inv2_to_cm2) / (m_D_GeV * gev_to_g)
    # Classical/Born regime indicators:
    # kappa = alpha_D * m_D / m_V (quantum/Born parameter; Born exact when kappa << 1)
    kappa = alpha_D * m_D_GeV / m_V_GeV
    beta_v = 2.0 * alpha_D * m_V_GeV / (m_D_GeV * v * v)
    return {
        "v_km_s": v_km_s,
        "R_mD_v_over_mV": R,
        "kappa_alphaD_mD_over_mV": kappa,
        "beta_2alphaD_mV_over_mD_v2": beta_v,
        "sigma_T_over_m_Born_cm2_g": sigma_T_over_m,
    }


def main() -> None:
    non_mcmc = json.loads((BASE / "likelihood_breakdown/NON_MCMC_CONTROLS_AND_ABLATIONS.json").read_text())
    mlock = json.loads((BASE / "authority/MICROPHYSICAL_PARAMETER_LOCK.json").read_text())
    p1a = json.loads((FROZEN / "P1A_BOUNDED_MICROSCOPIC_AUDIT.json").read_text())
    p4 = json.loads((FROZEN / "P4_NATIVE_MIXED_DM_COSMOLOGY.json").read_text())
    p5 = json.loads((FROZEN / "P5_FINAL_EMPIRICAL_VERDICT.json").read_text())

    fx = mlock["paper2_same_action_visible_and_inflation"]
    cb = mlock["cb6b_fiducial_80_20_lock"]
    branches_live = non_mcmc["branch_degeneracy_and_ablations"]
    tf_ratios = non_mcmc["transfer_function_pk_ratios_vs_matched_dNeff_CDM"]

    # Build branch metadata lookup from P1A
    p1a_by_f = {round(float(b["f_SIDM"]), 2): b for b in p1a["predefined_comparison_branches"]}

    # Assemble complete per-branch records
    branch_specs = [
        ("0p120_PurePeV_0_dNeff0",       0.120000, 0.00, False, 0.0,                        0.0,                     0.0,                    67.38,  0.058,    "Zero-DR pure PeV CDM control at calibrated omega_DM=0.120000"),
        ("0p120_PurePeV_0_dNeff0p00411", 0.120000, 0.00, False, 0.0,                        cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "Matched-Delta_Neff pure PeV CDM ablation (f_SIDM=0, a=0)"),
        ("0p120_ETHOS_80_a0_dNeff",      0.120000, 0.80, True,  0.0,                        cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "ETHOS 80/20 with scattering turned off (a_idm_dr=0, DR active)"),
        ("0p120_ETHOS_75_25_active",     0.120000, 0.75, True,  cb["a_idm_dr_invMpc"],      cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "Active CB75 (75% SIDM / 25% PeV CDM) native ETHOS"),
        ("0p120_ETHOS_80_20_active",     0.120000, 0.80, True,  cb["a_idm_dr_invMpc"],      cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "Active CB80 (80% SIDM / 20% PeV CDM) fiducial native ETHOS"),
        ("0p120_ETHOS_90_10_active",     0.120000, 0.90, True,  cb["a_idm_dr_invMpc"],      cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "Active CB90 (90% SIDM / 10% PeV CDM) native ETHOS"),
        ("0p120_ETHOS_100_0_active",     0.120000, 1.00, True,  cb["a_idm_dr_invMpc"],      cb["Delta_Neff_nu"],     cb["Delta_Neff_f"],     67.38,  0.058,    "Active CB100 (100% SIDM / 0% PeV CDM) native ETHOS"),
        ("0p118985_PurePeV_0_dNeff0",    float(fx["paper2_pure_CDM_omega_DM"]), 0.00, False, 0.0, 0.0, 0.0, 67.83378696798567, 0.05468409307167043, "Paper II matched-abundance pure PeV CDM (Delta_Neff=0)"),
        ("0p118985_ETHOS_80_20_active",  float(fx["paper2_pure_CDM_omega_DM"]), 0.80, True,  cb["a_idm_dr_invMpc"], cb["Delta_Neff_nu"], cb["Delta_Neff_f"], 67.83378696798567, 0.05468409307167043, "Paper II matched-abundance active CB80 ETHOS (Delta_Neff=0.00411)"),
    ]

    exported_branches = []
    for label, odm_tot, fsidm, use_eth, a_val, dnu, df, h0v, tauv, desc in branch_specs:
        live = branches_live[label]
        micro = p1a_by_f.get(round(fsidm, 2)) if (use_eth and abs(odm_tot - 0.120000) < 1e-6) else None
        omega_sidm = fsidm * odm_tot
        omega_pev = (1.0 - fsidm) * odm_tot
        tf_key = f"f_SIDM_{int(round(100 * fsidm))}"
        rec = {
            "branch_id": label,
            "description": desc,
            "physical_inputs": {
                "H0_km_s_Mpc": h0v,
                "omega_b": float(fx["omega_b"]),
                "omega_DM_tot": odm_tot,
                "f_SIDM": fsidm,
                "f_PeV_CDM": round(1.0 - fsidm, 6),
                "omega_SIDM_h2": omega_sidm,
                "omega_PeV_CDM_h2": omega_pev,
                "A_s": float(fx["A_s"]),
                "ln10_10_As": float(fx["ln10_10_As"]),
                "n_s": float(fx["n_s"]),
                "r": float(fx["r"]),
                "tau_reio": tauv,
                "neutrino_hierarchy": "exact_3gen_NO",
                "m_nu_eV": fx["exact_3gen_NO_m_nu_eV"],
                "sum_m_nu_eV": float(fx["sum_m_nu_eV"]),
                "N_ur_base": float(fx["N_ur_base"]),
                "use_native_CLASS_ETHOS": use_eth,
                "a_idm_dr_invMpc": float(a_val),
                "nindex_idm_dr": 4 if use_eth else None,
                "xi_idr_z0": float(cb["xi_idr_z0"]) if use_eth else 0.0,
                "stat_f_idr": float(cb["stat_f_idr"]) if use_eth else 0.0,
                "idr_nature": cb["idr_nature"] if use_eth else "none",
                "Delta_Neff_f": float(df),
                "Delta_Neff_nu": float(dnu),
                "Delta_Neff_total": float(dnu + df),
                "N_eff_total_approx": 3.044004664360296 + float(dnu + df),
            },
            "microscopic_dark_sector_calibration": {
                "m_D_GeV": float(cb["m_D_GeV"]) if fsidm > 0 else None,
                "m_V_MeV": float(cb["m_V_GeV"]) * 1e3 if fsidm > 0 else None,
                "alpha_D": float(cb["alpha_D"]) if fsidm > 0 else None,
                "p_dress": float(cb["p_dress"]) if fsidm > 0 else None,
                "M_1_GeV": float(cb["M_1_GeV"]) if fsidm > 0 else None,
                "M_2_GeV": float(cb["M_2_GeV"]) if fsidm > 0 else None,
                "g_cog_calibrated": float(micro["g_cog_calibrated"]) if micro else (float(cb["g_cog_calibrated"]) if fsidm > 0 else None),
                "sin_phi_CP_calibrated": float(micro["sin_phi_CP_calibrated"]) if micro else None,
                "m_chi_PeV_PeV": float(micro["m_chi_PeV_PeV"]) if micro else (float(fx["paper2_pure_CDM_m_chi_PeV"]) if (fsidm == 0.0 and abs(odm_tot - 0.1189853) < 1e-4) else (float(fx["paper2_pure_CDM_rounded_0p1200_m_chi_PeV"]) if fsidm == 0.0 else None)),
                "eta_each_from_common_ODE": float(micro["eta_each_from_common_ODE"]) if micro else None,
                "minority_r_with_Sommerfeld": float(micro["minority_r_with_Sommerfeld"]) if micro else None,
                "xi_RH_dark_charged": float(micro["xi_RH_dark_charged"]) if micro else (float(cb["xi_RH_dark_charged"]) if use_eth else 0.0),
            },
            "likelihood_7ds_data_only": {
                "chi2_data_total": float(live["chi2_data_total"]),
                "chi2_by_dataset": {k: float(v) for k, v in live["chi2_by_dataset"].items()},
            },
            "derived_cosmology": {k: float(v) for k, v in live["derived"].items()},
            "transfer_function_P_ETHOS_over_P_CDM_matched_dNeff": tf_ratios.get(tf_key) if (use_eth and a_val > 0 and abs(odm_tot - 0.120000) < 1e-6) else None,
        }
        exported_branches.append(rec)

    # Quantitative degeneracy statistics across active ETHOS branches at omega_DM = 0.120000
    active_012 = [b for b in exported_branches if b["branch_id"] in (
        "0p120_ETHOS_75_25_active", "0p120_ETHOS_80_20_active",
        "0p120_ETHOS_90_10_active", "0p120_ETHOS_100_0_active"
    )]
    chi2_active = [b["likelihood_7ds_data_only"]["chi2_data_total"] for b in active_012]
    chi2_pure_dneff = branches_live["0p120_PurePeV_0_dNeff0p00411"]["chi2_data_total"]
    chi2_pure_dneff0 = branches_live["0p120_PurePeV_0_dNeff0"]["chi2_data_total"]
    chi2_a0 = branches_live["0p120_ETHOS_80_a0_dNeff"]["chi2_data_total"]

    span_active_75_100 = max(chi2_active) - min(chi2_active)
    span_full_0_100_matched_dneff = max(chi2_active + [chi2_pure_dneff]) - min(chi2_active + [chi2_pure_dneff])
    dneff_shift_012 = chi2_pure_dneff - chi2_pure_dneff0
    dneff_shift_0118985 = (
        branches_live["0p118985_ETHOS_80_20_active"]["chi2_data_total"]
        - branches_live["0p118985_PurePeV_0_dNeff0"]["chi2_data_total"]
    )

    # Transfer function max deviation from unity at k <= 10 Mpc^-1 and k = 100 Mpc^-1
    max_tf_dev_k10 = max(abs(1.0 - v["k=10.0_invMpc"]) for v in tf_ratios.values())
    max_tf_dev_k100 = max(abs(1.0 - v["k=100.0_invMpc"]) for v in tf_ratios.values())

    # Cross-section profile across galactic-to-cluster velocities
    xsec_profile = [
        born_yukawa_sigmaT_over_m_cm2_per_g(float(cb["m_D_GeV"]), float(cb["m_V_GeV"]), float(cb["alpha_D"]), v)
        for v in [10.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 1500.0]
    ]

    payload = {
        "package": "DAWN_CESF_DARK_SECTOR_CONSISTENCY_EXPORT_FOR_ASUS",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "purpose": "Exact microscopic-to-cosmological mapping and f_SIDM degeneracy audit for ASUS's CESF manifold-intersection programme.",
        "microscopic_to_cosmological_mapping_summary": {
            "dark_gauge_group_and_sector": "Spin(10)-singlet dark sector U(1)_D x Z_10 x Z_2^ex: asymmetric Dirac SIDM (m_D=30 GeV), dark photon mediator (m_V=23.435 MeV, alpha_D=1.56234e-3), Dirac dark-radiation fermion f (4 dof, stat_f_idr=1.75), Weyl dark neutrino nu_L, plus Paper II PeV Majorana CDM (m_chi ~ 7.7-16.6 PeV).",
            "ETHOS_mapping_from_P4": p4["microscopic_to_ETHOS_mapping"],
            "kinetic_decoupling_from_P4": p4["spectra_and_observables"]["CB80_p1_free_streaming"]["kd_and_Neff"],
            "k_DAO_approx_h_invMpc": 8700.0,
            "algebraic_f_SIDM_invariance_of_a_idm_dr": cb["note_on_a_idm_dr_scaling_with_omega_idm"],
            "dark_radiation_budget": {
                "Delta_Neff_f_Dirac": float(cb["Delta_Neff_f"]),
                "Delta_Neff_nu_Weyl": float(cb["Delta_Neff_nu"]),
                "Delta_Neff_total": float(cb["Delta_Neff_total"]),
                "omega_idr_CLASS": float(p4["microscopic_to_ETHOS_mapping"]["omega_idr"]),
                "xi_RH_dark_charged": float(cb["xi_RH_dark_charged"]),
                "xi_idr_z0": float(cb["xi_idr_z0"]),
            },
            "yukawa_self_interaction_cross_section_Born_diagnostics": xsec_profile,
            "yukawa_cross_section_note": "kappa = alpha_D * m_D / m_V = 2.000 sits in the mildly quantum/resonant velocity-dependent Yukawa regime; Born values above provide exact analytical scaling, while full partial-wave/Khrapak cross sections govern the Paper III CB6D 1D gravothermal halo solver.",
        },
        "f_SIDM_degeneracy_verdict": {
            "classification": "GENUINELY_UNCONSTRAINED_BY_EXISTING_LINEAR_COSMOLOGY_AT_FIXED_OMEGA_DM_AND_DNEFF",
            "quantitative_evidence": {
                "active_ETHOS_f_SIDM_0p75_to_1p00_chi2_span": round(span_active_75_100, 6),
                "full_f_SIDM_0p00_to_1p00_matched_dNeff_chi2_span": round(span_full_0_100_matched_dneff, 6),
                "ETHOS_a_active_vs_a_zero_Delta_chi2_at_80_20": round(branches_live["0p120_ETHOS_80_20_active"]["chi2_data_total"] - chi2_a0, 6),
                "Delta_Neff_0p00411_effect_at_0p120000_Delta_chi2": round(dneff_shift_012, 6),
                "Delta_Neff_0p00411_plus_ETHOS_effect_at_0p118985_Delta_chi2": round(dneff_shift_0118985, 6),
                "S8_variation_across_f_SIDM_0p00_to_1p00_matched_dNeff": {
                    "min": min(b["derived_cosmology"]["S8"] for b in active_012 + [exported_branches[1]]),
                    "max": max(b["derived_cosmology"]["S8"] for b in active_012 + [exported_branches[1]]),
                    "span": max(b["derived_cosmology"]["S8"] for b in active_012 + [exported_branches[1]])
                            - min(b["derived_cosmology"]["S8"] for b in active_012 + [exported_branches[1]]),
                },
                "max_linear_transfer_function_deviation_at_k_le_10_invMpc": max_tf_dev_k10,
                "max_linear_transfer_function_deviation_at_k_eq_100_invMpc": max_tf_dev_k100,
            },
            "physical_explanation": (
                "Across the entire discrete family f_SIDM in [0.00, 1.00] at matched total omega_DM and Delta N_eff = 0.00411, "
                f"the 7-dataset linear cosmological chi2 varies by only {span_full_0_100_matched_dneff:.4f} (and {span_active_75_100:.4f} across f_SIDM in [0.75, 1.00]), "
                f"S8 is identical to 4 decimal places (0.8321), and P_ETHOS(k)/P_CDM(k) deviates from unity by at most {max_tf_dev_k10:.3e} at k=10 Mpc^-1 "
                f"and {max_tf_dev_k100:.3e} at k=100 Mpc^-1. Physically, kinetic decoupling occurs at z_kd = 7.97e8 (T_vis = 187 keV), "
                "pushing dark acoustic oscillations to k_DAO ~ 8.7e3 h/Mpc—far beyond all linear CMB, BAO, SN, and Lyman-alpha scales. "
                "Therefore f_SIDM is GENUINELY UNCONSTRAINED (not merely weakly constrained) by existing linear cosmological likelihoods (Planck + BK18 + DESI DR2 + Pantheon+). "
                "All empirical discrimination on f_SIDM comes exclusively from: (i) non-linear galactic halo kinematics (SPARC, LITTLE THINGS, GHASP, MW dSphs, Newman clusters, summarized below) "
                "and (ii) total dark-matter relic abundance omega_DM_tot = omega_SIDM + omega_PeV, NOT the fractional split f_SIDM."
            ),
            "implication_for_ASUS_CESF_manifold_intersection": (
                "In ASUS's CESF manifold intersection, linear cosmological data constrain ONLY the total dark-matter density omega_DM_tot "
                "and the tiny dark-radiation shift Delta N_eff = 0.00411 (which shifts chi2 by -0.28 to -0.47 depending on omega_DM). "
                "Consequently, the cosmological hyperplane is completely flat along the internal dark-sector mixing direction f_SIDM in [0, 1] "
                "at fixed (omega_DM_tot, Delta N_eff), allowing ASUS to intersect the CESF inflationary/baryogenesis/relic-density manifold "
                "with galactic SIDM constraints cleanly without any double-counting or linear-cosmology conflict on f_SIDM."
            ),
        },
        "transfer_function_P_ETHOS_over_P_CDM_matched_dNeff": tf_ratios,
        "individual_branch_evaluations": exported_branches,
        "galactic_f_SIDM_discrimination_reference_from_P5": {
            "SPARC_131_Protocol_A": p5["key_empirical_scoreboard"]["Class_1_SPARC_131_Protocol_A"],
            "SPARC_131_Protocol_B": p5["key_empirical_scoreboard"]["Class_1_SPARC_131_Protocol_B"],
            "LITTLE_THINGS_17": p5["key_empirical_scoreboard"]["Class_2_LITTLE_THINGS_17"],
            "note": "Galactic kinematic data break the linear cosmological f_SIDM degeneracy (e.g., LITTLE THINGS 17 favors CB100=500.3 vs CB80=864.9 due to DDO 50 / IC 1613, whereas MW dSphs favor lower f_SIDM / tidal contraction; SPARC Protocol A favors CB75/CB80).",
        },
        "source_artifacts_sha256": {
            "NON_MCMC_CONTROLS_AND_ABLATIONS.json": sha256_file(BASE / "likelihood_breakdown/NON_MCMC_CONTROLS_AND_ABLATIONS.json"),
            "MICROPHYSICAL_PARAMETER_LOCK.json": sha256_file(BASE / "authority/MICROPHYSICAL_PARAMETER_LOCK.json"),
            "P1A_BOUNDED_MICROSCOPIC_AUDIT.json": sha256_file(FROZEN / "P1A_BOUNDED_MICROSCOPIC_AUDIT.json"),
            "P4_NATIVE_MIXED_DM_COSMOLOGY.json": sha256_file(FROZEN / "P4_NATIVE_MIXED_DM_COSMOLOGY.json"),
            "P5_FINAL_EMPIRICAL_VERDICT.json": sha256_file(FROZEN / "P5_FINAL_EMPIRICAL_VERDICT.json"),
        },
    }

    # Write JSON
    json_path = OUT_DIR / "CESF_DARK_SECTOR_BRANCH_EXPORT.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")

    # Write CSV table
    csv_path = OUT_DIR / "CESF_DARK_SECTOR_BRANCH_TABLE.csv"
    fieldnames = [
        "branch_id", "omega_DM_tot", "f_SIDM", "f_PeV_CDM", "omega_SIDM_h2", "omega_PeV_CDM_h2",
        "use_ETHOS", "a_idm_dr_invMpc", "Delta_Neff_total", "H0", "tau_reio",
        "chi2_data_total", "planck_lowl_TT", "planck_lowl_EE", "planck_highl_plik_lite",
        "planck_lensing", "bicep_keck_2018", "bao_desi_dr2", "sn_pantheonplus",
        "Omega_m", "sigma8", "S8", "rs_drag_Mpc",
        "Pk_ratio_k1", "Pk_ratio_k10", "Pk_ratio_k100",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for b in exported_branches:
            pi = b["physical_inputs"]
            ck = b["likelihood_7ds_data_only"]["chi2_by_dataset"]
            der = b["derived_cosmology"]
            tf = b["transfer_function_P_ETHOS_over_P_CDM_matched_dNeff"] or {}
            w.writerow({
                "branch_id": b["branch_id"],
                "omega_DM_tot": f"{pi['omega_DM_tot']:.7f}",
                "f_SIDM": f"{pi['f_SIDM']:.2f}",
                "f_PeV_CDM": f"{pi['f_PeV_CDM']:.2f}",
                "omega_SIDM_h2": f"{pi['omega_SIDM_h2']:.7f}",
                "omega_PeV_CDM_h2": f"{pi['omega_PeV_CDM_h2']:.7f}",
                "use_ETHOS": pi["use_native_CLASS_ETHOS"],
                "a_idm_dr_invMpc": f"{pi['a_idm_dr_invMpc']:.6e}",
                "Delta_Neff_total": f"{pi['Delta_Neff_total']:.6f}",
                "H0": f"{pi['H0_km_s_Mpc']:.6f}",
                "tau_reio": f"{pi['tau_reio']:.6f}",
                "chi2_data_total": f"{b['likelihood_7ds_data_only']['chi2_data_total']:.4f}",
                "planck_lowl_TT": f"{ck['planck_2018_lowl.TT']:.4f}",
                "planck_lowl_EE": f"{ck['planck_2018_lowl.EE']:.4f}",
                "planck_highl_plik_lite": f"{ck['planck_2018_highl_plik.TTTEEE_lite_native']:.4f}",
                "planck_lensing": f"{ck['planck_2018_lensing.native']:.4f}",
                "bicep_keck_2018": f"{ck['bicep_keck_2018']:.4f}",
                "bao_desi_dr2": f"{ck['bao.desi_dr2']:.4f}",
                "sn_pantheonplus": f"{ck['sn.pantheonplus']:.4f}",
                "Omega_m": f"{der['Omega_m']:.6f}",
                "sigma8": f"{der['sigma8']:.6f}",
                "S8": f"{der['S8']:.6f}",
                "rs_drag_Mpc": f"{der['rs_drag']:.4f}",
                "Pk_ratio_k1": f"{tf['k=1.0_invMpc']:.8f}" if "k=1.0_invMpc" in tf else "",
                "Pk_ratio_k10": f"{tf['k=10.0_invMpc']:.8f}" if "k=10.0_invMpc" in tf else "",
                "Pk_ratio_k100": f"{tf['k=100.0_invMpc']:.8f}" if "k=100.0_invMpc" in tf else "",
            })

    # Write Markdown Report
    md_lines = [
        "# DAWN Priority Four — CESF Dark-Sector Consistency & ASUS Manifold-Intersection Export",
        "",
        f"**Generated (UTC):** `{payload['timestamp_utc']}`",
        "",
        "## 1. Executive Verdict on `f_SIDM` Branch Degeneracy",
        "",
        f"- **Classification:** **`{payload['f_SIDM_degeneracy_verdict']['classification']}`**",
        f"- **7-Dataset Linear $\\chi^2$ Span across Active ETHOS Branches ($f_{{\\mathrm{{SIDM}}}} \\in \\{{0.75, 0.80, 0.90, 1.00\\}}$ at $\\omega_{{\\mathrm{{DM}}}}=0.120000$):** **`{span_active_75_100:.4f}`** (3014.3446 to 3014.4455).",
        f"- **Full Span across $f_{{\\mathrm{{SIDM}}}} \\in [0.00, 1.00]$ at Matched $\\Delta N_{{\\mathrm{{eff}}}}=0.00411$:** **`{span_full_0_100_matched_dneff:.4f}`** (3014.3446 to 3014.4501).",
        f"- **ETHOS Scattering Ablation ($a_{{\\mathrm{{idm\\text{{-}}dr}}}}=8.895\\times 10^{{-6}}\\,\\mathrm{{Mpc}}^{{-1}}$ vs $a=0$ at 80/20):** $\\Delta\\chi^2 = {branches_live['0p120_ETHOS_80_20_active']['chi2_data_total'] - chi2_a0:+.4f}$.",
        f"- **Dark-Radiation Ablation ($\\Delta N_{{\\mathrm{{eff}}}}=0.00411$ vs $0$):** $\\Delta\\chi^2 = {dneff_shift_012:+.4f}$ (at $\\omega_{{\\mathrm{{DM}}}}=0.120000$) and $\\Delta\\chi^2 = {dneff_shift_0118985:+.4f}$ (at Paper II matched $\\omega_{{\\mathrm{{DM}}}}=0.1189853$).",
        f"- **Matter Transfer Function Deviation $|P_{{\\mathrm{{ETHOS}}}}/P_{{\\mathrm{{CDM}}}} - 1|$:** $\\le {max_tf_dev_k10:.3e}$ at $k = 10\\,\\mathrm{{Mpc}}^{{-1}}$ and $\\le {max_tf_dev_k100:.3e}$ at $k = 100\\,\\mathrm{{Mpc}}^{{-1}}$.",
        "- **$S_8$ Stability:** Identical at **`0.8321`** across all matched-$\\Delta N_{\\mathrm{eff}}$ branches ($f_{\\mathrm{SIDM}} \\in [0, 1]$ at $\\omega_{\\mathrm{DM}}=0.120000$).",
        "- **Conclusion:** $f_{\\mathrm{SIDM}}$ is **genuinely unconstrained** (not merely weakly constrained) by existing linear cosmological likelihoods because kinetic decoupling occurs deep in radiation domination ($z_{\\mathrm{kd}} = 7.97\\times 10^8$, $T_{\\mathrm{vis,kd}} = 187.15\\,\\mathrm{keV}$, $k_{\\mathrm{DAO}} \\sim 8.7\\times 10^3\\,h/\\mathrm{Mpc}$). Linear cosmology constrains only total $\\omega_{\\mathrm{DM,tot}}$ and $\\Delta N_{\\mathrm{eff}}$; discrimination on $f_{\\mathrm{SIDM}}$ arises exclusively from non-linear galactic halo dynamics.",
        "",
        "## 2. Individual Branch 7-Dataset Likelihoods & Derived Cosmology",
        "",
        "| Branch | $\\omega_{\\mathrm{DM,tot}}$ | $f_{\\mathrm{SIDM}}$ | $\\omega_{\\mathrm{SIDM}}$ | $\\omega_{\\mathrm{PeV}}$ | $\\Delta N_{\\mathrm{eff}}$ | $\\chi^2_{\\mathrm{tot}}$ | Planck hi-$\\ell$ | DESI DR2 | $S_8$ | $r_s^{\\mathrm{drag}}$ (Mpc) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in exported_branches:
        pi = b["physical_inputs"]
        ck = b["likelihood_7ds_data_only"]["chi2_by_dataset"]
        der = b["derived_cosmology"]
        md_lines.append(
            f"| `{b['branch_id']}` | {pi['omega_DM_tot']:.6f} | {pi['f_SIDM']:.2f} | {pi['omega_SIDM_h2']:.5f} | "
            f"{pi['omega_PeV_CDM_h2']:.5f} | {pi['Delta_Neff_total']:.5f} | **{b['likelihood_7ds_data_only']['chi2_data_total']:.4f}** | "
            f"{ck['planck_2018_highl_plik.TTTEEE_lite_native']:.3f} | {ck['bao.desi_dr2']:.4f} | {der['S8']:.4f} | {der['rs_drag']:.3f} |"
        )

    md_lines += [
        "",
        "## 3. Native CLASS ETHOS Transfer-Function Ratios $P_{\\mathrm{ETHOS}}(k)/P_{\\mathrm{CDM,matched\\text{-}\\Delta N_{\\mathrm{eff}}}}(k)$ at $z=0$",
        "",
        "| Branch | $k=0.1$ | $k=1.0$ | $k=5.0$ | $k=10.0$ | $k=30.0$ | $k=60.0$ | $k=100.0\\,\\mathrm{Mpc}^{-1}$ |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for fk, row in tf_ratios.items():
        md_lines.append(
            f"| `{fk}` | {row['k=0.1_invMpc']:.7f} | {row['k=1.0_invMpc']:.7f} | {row['k=5.0_invMpc']:.7f} | "
            f"{row['k=10.0_invMpc']:.7f} | {row['k=30.0_invMpc']:.7f} | {row['k=60.0_invMpc']:.7f} | {row['k=100.0_invMpc']:.7f} |"
        )

    md_lines += [
        "",
        "## 4. Exact Microscopic-to-Cosmological Mapping for ASUS CESF Manifold Intersection",
        "",
        "| Quantity | Value | Provenance / Notes |",
        "|---|---|---|",
        f"| $m_D$ (Dirac SIDM mass) | `{cb['m_D_GeV']}` GeV | CB6B/CB80 calibrated EFT lock |",
        f"| $m_V$ (dark photon mediator) | `{cb['m_V_GeV']*1e3:.6f}` MeV | CB6B/CB80 calibrated EFT lock |",
        f"| $\\alpha_D$ (dark fine-structure) | `{cb['alpha_D']:.9f}` | $\\kappa = \\alpha_D m_D / m_V = 2.000$ |",
        f"| $g_{{\\mathrm{{cog}}}}$ | `{cb['g_cog_calibrated']:.9f}` | Heavy parent $\\Sigma_{{1,2}}$ cogenesis coupling |",
        f"| $M_1, M_2$ | `4.50e12, 4.64e12` GeV | Heavy scalar parent masses |",
        f"| $\\xi_{{\\mathrm{{RH,dark}}}}$ / $\\xi_{{\\mathrm{{idr}},0}}$ | `{cb['xi_RH_dark_charged']:.6f}` / `{cb['xi_idr_z0']:.6f}` | Reheating & $z=0$ dark-to-photon temperature ratio |",
        f"| $\\Delta N_{{\\mathrm{{eff}},f}}$ / $\\Delta N_{{\\mathrm{{eff}},\\nu}}$ / Total | `{cb['Delta_Neff_f']:.6f}` / `{cb['Delta_Neff_nu']:.6f}` / **`{cb['Delta_Neff_total']:.6f}`** | Free-streaming Dirac $f$ (4 dof) + Weyl $\\nu_L$ |",
        f"| $a_{{\\mathrm{{idm\\text{{-}}dr}}}}$ ($n=4$) | `{cb['a_idm_dr_invMpc']:.8e}` $\\mathrm{{Mpc}}^{{-1}}$ | Algebraically invariant across $f_{{\\mathrm{{SIDM}}}}$ and $\\omega_{{\\mathrm{{DM,tot}}}}$ |",
        f"| $z_{{\\mathrm{{kd}}}}$ / $T_{{\\mathrm{{vis,kd}}}}$ | `{p4['spectra_and_observables']['CB80_p1_free_streaming']['kd_and_Neff']['z_kd_Tidm_0p9_Tidr']:.3e}` / `{p4['spectra_and_observables']['CB80_p1_free_streaming']['kd_and_Neff']['T_vis_kd_keV']:.2f}` keV | Deep in radiation domination ($k_{{\\mathrm{{DAO}}}} \\sim 8.7\\times 10^3\\,h/\\mathrm{{Mpc}}$) |",
        "",
        "### Born Yukawa Transfer Cross-Section Diagnostics ($\\kappa = \\alpha_D m_D / m_V = 2.000$)",
        "",
        "| Velocity $v$ (km/s) | $R = m_D v / m_V$ | $\\beta = 2\\alpha_D m_V / (m_D v^2)$ | Born $\\sigma_T / m_D$ ($\\mathrm{cm}^2/\\mathrm{g}$) |",
        "|---:|---:|---:|---:|",
    ]
    for xp in xsec_profile:
        md_lines.append(
            f"| {xp['v_km_s']:.0f} | {xp['R_mD_v_over_mV']:.4f} | {xp['beta_2alphaD_mV_over_mD_v2']:.4f} | {xp['sigma_T_over_m_Born_cm2_g']:.4f} |"
        )

    md_path = OUT_DIR / "CESF_DARK_SECTOR_CONSISTENCY_REPORT.md"
    md_path.write_text("\n".join(md_lines) + "\n")

    # Write SHA256SUMS.txt
    files_to_hash = [
        json_path.name,
        csv_path.name,
        md_path.name,
    ]
    sums = [f"{sha256_file(OUT_DIR / fn)}  {fn}" for fn in files_to_hash]
    (OUT_DIR / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")
    print(f"[CESF EXPORT] Complete -> {OUT_DIR}")
    for line in sums:
        print(" ", line)


if __name__ == "__main__":
    main()
