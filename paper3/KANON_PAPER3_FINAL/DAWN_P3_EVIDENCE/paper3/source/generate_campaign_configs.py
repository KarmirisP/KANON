#!/usr/bin/env python3
"""
Generate all YAML configurations for the KANON_P3_MCMC_FINAL campaign
and initialize RUN_MANIFEST.json.

Every model uses:
  - Identical 7-dataset likelihood combination (or 6-dataset DESI-excluded ablation for D02-D04)
  - Identical 8 shared nuisance parameters (A_planck + 7 BK18 foregrounds) with native Cobaya priors
  - Identical CLASS v3.2.3 nonlinear prescription (`hmcode`, `nonlinear_min_k_max=5.0`,
    `l_max_scalars=2508`, default perturbation tolerance `1e-5`), verified against `k_max=25`
    to `+0.0014` in total 7-dataset chi^2.
  - Exact 3-generation normal-ordered massive neutrinos `m_nu = (0.002500, 0.008969, 0.050202) eV`
    and full-precision Paper II + CB6B microphysical locks for all KANON runs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import yaml

BASE = Path("/home/unbinder/projects/KANON_PAPER3_MCMC_FINAL")
CFG_DIR = BASE / "configs"
CFG_DIR.mkdir(parents=True, exist_ok=True)

AUTH_ML = json.loads((BASE / "authority/MICROPHYSICAL_PARAMETER_LOCK.json").read_text())
PAPER2_COSMO = json.loads(
    Path("/home/unbinder/projects/KANON_GITHUB_EDITORIAL_V1_1_1/authorities/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json").read_text()
)
RC8_STAGE4 = json.loads(
    Path("/home/unbinder/projects/GRAVAUDIT_TOURNAMENT/RC8_MINIMAL_EXPB_Q2MAJ_V1_20261204/stage4_observational_verification.json").read_text()
)

PACKAGES_PATH = "/home/unbinder/opt/cobaya_pkgs"

LIKS_7 = {
    "planck_2018_lowl.TT": None,
    "planck_2018_lowl.EE": None,
    "planck_2018_highl_plik.TTTEEE_lite_native": None,
    "planck_2018_lensing.native": None,
    "bicep_keck_2018": None,
    "bao.desi_dr2": None,
    "sn.pantheonplus": None,
}
LIKS_6_NODESI = {k: v for k, v in LIKS_7.items() if k != "bao.desi_dr2"}

NUIS_8 = [
    "A_planck", "BBdust", "BBsync", "BBalphadust",
    "BBbetadust", "BBalphasync", "BBbetasync", "BBdustsynccorr",
]
STEP_NUIS = {
    "A_planck": 0.0020,
    "BBdust": 0.25,
    "BBsync": 0.35,
    "BBalphadust": 0.10,
    "BBbetadust": 0.06,
    "BBalphasync": 0.15,
    "BBbetasync": 0.15,
    "BBdustsynccorr": 0.12,
}

FX = AUTH_ML["paper2_same_action_visible_and_inflation"]
CB6B = AUTH_ML["cb6b_fiducial_80_20_lock"]
BP_P2 = PAPER2_COSMO["best_point"]
BP_LCDM = RC8_STAGE4["detailed_results"]["LCDM_6p"]["best_point"]
MNU_STR = ", ".join(f"{float(x):.6f}" for x in FX["exact_3gen_NO_m_nu_eV"])

INIT_NUIS_P2 = {k: float(BP_P2[k]) for k in NUIS_8}
INIT_NUIS_LCDM = {k: float(BP_LCDM[k]) for k in NUIS_8}

DERIVED_COMMON = {
    "Omega_m": None,
    "Omega_Lambda": None,
    "sigma8": None,
    "S8": None,
    "rs_drag": None,
    "z_drag": None,
    "z_eq": None,
    "age": None,
    "theta_s_100": None,
    "Neff": None,
    "fsigma8_z0": None,
}


def lcdm_theory_block():
    # Use KanonEthosTheory with use_ethos=False, include_tensors=False, N_ncdm=1 (m=0.06), N_ur=2.0328
    # Verified identical to native classy to < 1e-4, with unified derived params (S8, rs_drag, z_drag, z_eq, fsigma8_z0)!
    return {
        "kanon_ethos_theory.KanonEthosTheory": {
            "use_ethos": False,
            "f_sidm": 0.0,
            "include_tensors": False,
            "N_ncdm": 1,
            "deg_ncdm": 1.0,
            "m_ncdm": 0.06,
            "T_ncdm": 0.71611,
            "N_ur_base": 2.0328,
            "non_linear": "hmcode",
            "nonlinear_min_k_max": 5.0,
            "l_max_scalars": 2508,
        }
    }


def kanon_theory_block(use_ethos: bool, f_sidm: float):
    return {
        "kanon_ethos_theory.KanonEthosTheory": {
            "use_ethos": bool(use_ethos),
            "f_sidm": float(f_sidm),
            "include_tensors": True,
            "m_idm_eV": 30.0e9,
            "xi_idr": float(CB6B["xi_idr_z0"]),
            "stat_f_idr": 1.75,
            "idr_nature": "free_streaming",
            "a_idm_dr": float(CB6B["a_idm_dr_invMpc"]),
            "nindex_idm_dr": 4,
            "N_ur_base": float(FX["N_ur_base"]),
            "dNeff_nu": float(CB6B["Delta_Neff_nu"]) if use_ethos else 0.0,
            "dNeff_f": float(CB6B["Delta_Neff_f"]) if use_ethos else 0.0,
            "N_ncdm": 3,
            "m_ncdm": MNU_STR,
            "T_ncdm": "0.71611, 0.71611, 0.71611",
            "non_linear": "hmcode",
            "nonlinear_min_k_max": 5.0,
            "l_max_scalars": 2508,
            "l_max_tensors": 600,
        }
    }


def build_configs():
    specs = []

    # --- PRIORITY A: ESSENTIAL CONVERGED MODELS ---

    # P3-A01: Standard 6-param LCDM
    specs.append({
        "run_id": "P3-A01_LCDM_6p",
        "priority": "A",
        "description": "Standard flat 6-parameter LCDM baseline (identical 7-dataset likelihood + 8 nuisances)",
        "liks": LIKS_7,
        "theory": lcdm_theory_block(),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "omega_b": {"prior": {"min": 0.020, "max": 0.025}},
            "omega_cdm": {"prior": {"min": 0.095, "max": 0.145}},
            "logA": {"prior": {"min": 2.8, "max": 3.3}},
            "n_s": {"prior": {"min": 0.92, "max": 1.02}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "r": 0.0,
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "omega_b", "omega_cdm", "logA", "n_s", "tau_reio"],
        "init_cosmo": {
            "H0": float(BP_LCDM["H0"]),
            "omega_b": float(BP_LCDM["omega_b"]),
            "omega_cdm": float(BP_LCDM["omega_cdm"]),
            "logA": float(BP_LCDM["logA"]),
            "n_s": float(BP_LCDM["n_s"]),
            "tau_reio": float(BP_LCDM["tau_reio"]),
        },
        "init_nuis": INIT_NUIS_LCDM,
        "step_cosmo": {"H0": 0.25, "omega_b": 0.00010, "omega_cdm": 0.00060, "logA": 0.010, "n_s": 0.0030, "tau_reio": 0.0050},
        "seed": 10101,
        "n_adapt": 160,
        "min_prod": 480,
        "max_steps": 3500,
    })

    # P3-A02: Matched-abundance KANON 80/20 (omega_DM = 0.1189853001)
    specs.append({
        "run_id": "P3-A02_KANON_80_20_matched_0p118985",
        "priority": "A",
        "description": "Paper II matched-abundance KANON 80/20 (locked Paper II visible/inflation/3-gen m_nu + native ETHOS 80/20 at omega_DM=0.1189853)",
        "liks": LIKS_7,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "omega_b": float(FX["omega_b"]),
            "omega_DM_tot": float(PAPER2_COSMO["frozen_same_action_inputs"]["omega_cdm"]),
            "A_s": float(FX["A_s"]),
            "n_s": float(FX["n_s"]),
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "tau_reio"],
        "init_cosmo": {"H0": float(BP_P2["H0"]), "tau_reio": float(BP_P2["tau_reio"])},
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.08, "tau_reio": 0.0040},
        "seed": 10201,
        "n_adapt": 80,
        "min_prod": 380,
        "max_steps": 2500,
    })

    # P3-A03: Calibrated CB6B KANON 80/20 (omega_DM = 0.120000)
    specs.append({
        "run_id": "P3-A03_KANON_80_20_calibrated_0p120000",
        "priority": "A",
        "description": "Authoritative CB6B calibrated KANON 80/20 (locked Paper II visible/inflation/3-gen m_nu + native ETHOS 80/20 at omega_DM=0.120000)",
        "liks": LIKS_7,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "omega_b": float(FX["omega_b"]),
            "omega_DM_tot": 0.120000,
            "A_s": float(FX["A_s"]),
            "n_s": float(FX["n_s"]),
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "tau_reio"],
        "init_cosmo": {"H0": 67.38, "tau_reio": 0.058},
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.08, "tau_reio": 0.0040},
        "seed": 10301,
        "n_adapt": 80,
        "min_prod": 380,
        "max_steps": 2500,
    })

    # P3-A04: Extended KANON 80/20 free-abundance diagnostic
    specs.append({
        "run_id": "P3-A04_KANON_80_20_free_omegaDM",
        "priority": "A",
        "description": "Phenomenological extended-abundance KANON 80/20 (Paper II visible/inflation/3-gen m_nu locked, omega_DM_tot free)",
        "liks": LIKS_7,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "omega_DM_tot": {"prior": {"min": 0.095, "max": 0.145}},
            "omega_b": float(FX["omega_b"]),
            "A_s": float(FX["A_s"]),
            "n_s": float(FX["n_s"]),
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "tau_reio", "omega_DM_tot"],
        "init_cosmo": {"H0": 68.10, "tau_reio": 0.055, "omega_DM_tot": 0.1184},
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.25, "tau_reio": 0.0045, "omega_DM_tot": 0.00055},
        "seed": 10401,
        "n_adapt": 100,
        "min_prod": 420,
        "max_steps": 2800,
    })

    # P3-A05: Matched fixed-abundance LCDM at 0.1189853
    specs.append({
        "run_id": "P3-A05_LCDM_fixed_0p118985",
        "priority": "A",
        "description": "Matched fixed-abundance LCDM control at omega_cdm = 0.1189853001",
        "liks": LIKS_7,
        "theory": lcdm_theory_block(),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "omega_b": {"prior": {"min": 0.020, "max": 0.025}},
            "omega_cdm": float(PAPER2_COSMO["frozen_same_action_inputs"]["omega_cdm"]),
            "logA": {"prior": {"min": 2.8, "max": 3.3}},
            "n_s": {"prior": {"min": 0.92, "max": 1.02}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "r": 0.0,
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "omega_b", "logA", "n_s", "tau_reio"],
        "init_cosmo": {
            "H0": 67.85,
            "omega_b": float(BP_LCDM["omega_b"]),
            "logA": float(BP_LCDM["logA"]),
            "n_s": float(BP_LCDM["n_s"]),
            "tau_reio": float(BP_LCDM["tau_reio"]),
        },
        "init_nuis": INIT_NUIS_LCDM,
        "step_cosmo": {"H0": 0.12, "omega_b": 0.00010, "logA": 0.010, "n_s": 0.0030, "tau_reio": 0.0050},
        "seed": 10501,
        "n_adapt": 140,
        "min_prod": 440,
        "max_steps": 3000,
    })

    # P3-A06: Matched fixed-abundance LCDM at 0.120000
    specs.append({
        "run_id": "P3-A06_LCDM_fixed_0p120000",
        "priority": "A",
        "description": "Matched fixed-abundance LCDM control at omega_cdm = 0.120000",
        "liks": LIKS_7,
        "theory": lcdm_theory_block(),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "omega_b": {"prior": {"min": 0.020, "max": 0.025}},
            "omega_cdm": 0.120000,
            "logA": {"prior": {"min": 2.8, "max": 3.3}},
            "n_s": {"prior": {"min": 0.92, "max": 1.02}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "r": 0.0,
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "omega_b", "logA", "n_s", "tau_reio"],
        "init_cosmo": {
            "H0": 67.45,
            "omega_b": float(BP_LCDM["omega_b"]),
            "logA": float(BP_LCDM["logA"]),
            "n_s": float(BP_LCDM["n_s"]),
            "tau_reio": float(BP_LCDM["tau_reio"]),
        },
        "init_nuis": INIT_NUIS_LCDM,
        "step_cosmo": {"H0": 0.12, "omega_b": 0.00010, "logA": 0.010, "n_s": 0.0030, "tau_reio": 0.0050},
        "seed": 10601,
        "n_adapt": 140,
        "min_prod": 440,
        "max_steps": 3000,
    })

    # --- PRIORITY B: PHYSICAL BRANCH CONTROLS ---
    for rid, desc, use_eth, fsidm, odm, h0_init, seed in [
        ("P3-B01a_Pure_PeV_CDM_0p118985", "Paper II pure PeV CDM baseline (f_SIDM=0, omega_DM=0.1189853, dNeff=0)", False, 0.0, float(PAPER2_COSMO["frozen_same_action_inputs"]["omega_cdm"]), float(BP_P2["H0"]), 20101),
        ("P3-B01b_Pure_PeV_CDM_0p120000", "Pure PeV CDM control at CB6B calibrated omega_DM=0.120000 (f_SIDM=0, dNeff=0)", False, 0.0, 0.120000, 67.38, 20151),
        ("P3-B02_Pure_SIDM_100_0_0p120000", "Pure SIDM branch control (f_SIDM=1.00, omega_DM=0.120000, native ETHOS)", True, 1.00, 0.120000, 67.38, 20201),
        ("P3-B03_Mixed_75_25_0p120000", "Mixed 75/25 branch control (f_SIDM=0.75, omega_DM=0.120000, native ETHOS)", True, 0.75, 0.120000, 67.38, 20301),
        ("P3-B04_Mixed_90_10_0p120000", "Mixed 90/10 branch control (f_SIDM=0.90, omega_DM=0.120000, native ETHOS)", True, 0.90, 0.120000, 67.38, 20401),
    ]:
        specs.append({
            "run_id": rid,
            "priority": "B",
            "description": desc,
            "liks": LIKS_7,
            "theory": kanon_theory_block(use_ethos=use_eth, f_sidm=fsidm),
            "params": {
                "H0": {"prior": {"min": 55.0, "max": 80.0}},
                "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
                "omega_b": float(FX["omega_b"]),
                "omega_DM_tot": odm,
                "A_s": float(FX["A_s"]),
                "n_s": float(FX["n_s"]),
                "r": float(FX["r"]),
                **DERIVED_COMMON,
            },
            "cosmo_params": ["H0", "tau_reio"],
            "init_cosmo": {"H0": h0_init, "tau_reio": float(BP_P2["tau_reio"])},
            "init_nuis": INIT_NUIS_P2,
            "step_cosmo": {"H0": 0.08, "tau_reio": 0.0040},
            "seed": seed,
            "n_adapt": 80,
            "min_prod": 360,
            "max_steps": 2500,
        })

    # --- PRIORITY D: DESI DR2 ABLATIONS & OUT-OF-SAMPLE PREDICTIONS ---

    # P3-D01: Full 6-cosmo-param KANON 80/20 (isolates ETHOS + dNeff + r + 3-gen m_nu from fixed Paper II inflation/baryon/DM)
    specs.append({
        "run_id": "P3-D01_KANON_80_20_full6p_cosmo",
        "priority": "D",
        "description": "Ablation: full 6-cosmo-parameter KANON 80/20 with native ETHOS, dNeff=+0.00411, r=0.00488, 3-gen NO m_nu",
        "liks": LIKS_7,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "omega_b": {"prior": {"min": 0.020, "max": 0.025}},
            "omega_DM_tot": {"prior": {"min": 0.095, "max": 0.145}},
            "logA": {"prior": {"min": 2.8, "max": 3.3}},
            "n_s": {"prior": {"min": 0.92, "max": 1.02}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "omega_b", "omega_DM_tot", "logA", "n_s", "tau_reio"],
        "init_cosmo": {
            "H0": 68.05, "omega_b": 0.02246, "omega_DM_tot": 0.1186,
            "logA": 3.043, "n_s": 0.968, "tau_reio": 0.055,
        },
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.25, "omega_b": 0.00010, "omega_DM_tot": 0.00060, "logA": 0.010, "n_s": 0.0030, "tau_reio": 0.0050},
        "seed": 30101,
        "n_adapt": 140,
        "min_prod": 440,
        "max_steps": 3200,
    })

    # P3-D02: DESI-excluded 6-dataset LCDM_6p
    specs.append({
        "run_id": "P3-D02_LCDM_6p_noDESI",
        "priority": "D",
        "description": "DESI-excluded 6-dataset LCDM_6p posterior for out-of-sample DESI DR2 prediction",
        "liks": LIKS_6_NODESI,
        "theory": lcdm_theory_block(),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "omega_b": {"prior": {"min": 0.020, "max": 0.025}},
            "omega_cdm": {"prior": {"min": 0.095, "max": 0.145}},
            "logA": {"prior": {"min": 2.8, "max": 3.3}},
            "n_s": {"prior": {"min": 0.92, "max": 1.02}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "r": 0.0,
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "omega_b", "omega_cdm", "logA", "n_s", "tau_reio"],
        "init_cosmo": {
            "H0": 67.45, "omega_b": 0.02238, "omega_cdm": 0.1198,
            "logA": 3.045, "n_s": 0.965, "tau_reio": 0.055,
        },
        "init_nuis": INIT_NUIS_LCDM,
        "step_cosmo": {"H0": 0.35, "omega_b": 0.00012, "omega_cdm": 0.00080, "logA": 0.011, "n_s": 0.0035, "tau_reio": 0.0055},
        "seed": 30201,
        "n_adapt": 150,
        "min_prod": 460,
        "max_steps": 3500,
    })

    # P3-D03: DESI-excluded 6-dataset KANON 80/20 calibrated 0.120000
    specs.append({
        "run_id": "P3-D03_KANON_80_20_0p120000_noDESI",
        "priority": "D",
        "description": "DESI-excluded 6-dataset KANON 80/20 (0.120000) posterior for out-of-sample DESI DR2 prediction",
        "liks": LIKS_6_NODESI,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "omega_b": float(FX["omega_b"]),
            "omega_DM_tot": 0.120000,
            "A_s": float(FX["A_s"]),
            "n_s": float(FX["n_s"]),
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "tau_reio"],
        "init_cosmo": {"H0": 67.35, "tau_reio": 0.057},
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.08, "tau_reio": 0.0040},
        "seed": 30301,
        "n_adapt": 80,
        "min_prod": 360,
        "max_steps": 2500,
    })

    # P3-D04: DESI-excluded 6-dataset KANON 80/20 free omega_DM
    specs.append({
        "run_id": "P3-D04_KANON_80_20_free_omegaDM_noDESI",
        "priority": "D",
        "description": "DESI-excluded 6-dataset KANON 80/20 (free omega_DM) posterior for out-of-sample DESI DR2 prediction",
        "liks": LIKS_6_NODESI,
        "theory": kanon_theory_block(use_ethos=True, f_sidm=0.80),
        "params": {
            "H0": {"prior": {"min": 55.0, "max": 80.0}},
            "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
            "omega_DM_tot": {"prior": {"min": 0.095, "max": 0.145}},
            "omega_b": float(FX["omega_b"]),
            "A_s": float(FX["A_s"]),
            "n_s": float(FX["n_s"]),
            "r": float(FX["r"]),
            **DERIVED_COMMON,
        },
        "cosmo_params": ["H0", "tau_reio", "omega_DM_tot"],
        "init_cosmo": {"H0": 67.50, "tau_reio": 0.055, "omega_DM_tot": 0.1197},
        "init_nuis": INIT_NUIS_P2,
        "step_cosmo": {"H0": 0.30, "tau_reio": 0.0045, "omega_DM_tot": 0.00075},
        "seed": 30401,
        "n_adapt": 100,
        "min_prod": 400,
        "max_steps": 2800,
    })

    manifest = {"campaign_id": "KANON_P3_MCMC_FINAL", "runs": {}}

    for s in specs:
        rid = s["run_id"]
        chain_prefix = BASE / "chains" / rid / rid
        cfg_doc = {
            "run_id": rid,
            "priority": s["priority"],
            "description": s["description"],
            "output_prefix": str(chain_prefix),
            "cobaya_model": {
                "packages_path": PACKAGES_PATH,
                "likelihood": s["liks"],
                "theory": s["theory"],
                "params": s["params"],
            },
            "mcmc_options": {
                "cosmo_params": s["cosmo_params"],
                "nuis_params": NUIS_8,
                "derived_monitor": ["Omega_m", "sigma8", "S8", "rs_drag"],
                "init_point": {**s["init_cosmo"], **s["init_nuis"]},
                "hessian_steps_cosmo": s["step_cosmo"],
                "hessian_steps_nuis": STEP_NUIS,
                "seed": s["seed"],
                "n_adapt_per_chain": s["n_adapt"],
                "check_every_per_chain": 60,
                "min_prod_steps_per_chain": s["min_prod"],
                "max_steps_per_chain": s["max_steps"],
                "p_independence": 0.70,
                "student_t_df": 5.0,
                "student_t_scale": 1.05,
                "k_fast_steps": 20,
                "target_Rminus1": 0.005,
                "target_rhat": 1.008,
                "target_bulk_ess": 1200.0,
                "target_tail_ess": 500.0,
            },
        }
        cfg_file = CFG_DIR / f"{rid}.yaml"
        cfg_file.write_text(yaml.safe_dump(cfg_doc, sort_keys=False))
        manifest["runs"][rid] = {
            "priority": s["priority"],
            "description": s["description"],
            "config_path": str(cfg_file),
            "chain_prefix": str(chain_prefix),
            "sampled_cosmo": s["cosmo_params"],
            "sampled_nuis": NUIS_8,
            "derived_monitor": ["Omega_m", "sigma8", "S8", "rs_drag"],
            "status": "QUEUED",
        }

    (BASE / "RUN_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Generated {len(specs)} campaign configs in {CFG_DIR} and initialized RUN_MANIFEST.json")


if __name__ == "__main__":
    build_configs()
