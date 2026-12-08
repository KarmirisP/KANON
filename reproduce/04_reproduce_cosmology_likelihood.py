#!/usr/bin/env python3
"""
KANON Reproducibility Suite — Tier 4: Full 7-Dataset Cosmological Likelihood
Reproduction (CLASS v3.2.3 + Cobaya v3.5.7, Strictly Repository-Relative)
===============================================================================
Reproduces the live 7-dataset regression for KANON-ID1-S135-Z2-EQ reported in
Paper II (Rev. 2) without any hardcoded local machine paths and without
redistributing restricted third-party cosmological likelihood datasets.

Datasets (external; acquire via cobaya-install, see REPRODUCIBILITY.md):
  1. planck_2018_lowl.TT
  2. planck_2018_lowl.EE
  3. planck_2018_highl_plik.TTTEEE_lite_native
  4. planck_2018_lensing.native
  5. bicep_keck_2018
  6. bao.desi_dr2
  7. sn.pantheonplus

Modes:
  --check-only              Verify Python/CLASS/Cobaya versions and dataset
                            availability without running full likelihoods.
  --eval-bestfit            Evaluate exact 3-generation normal-ordering CLASS +
                            Cobaya 7-dataset likelihood at the published
                            S135-Z2-EQ best-fit point (target chi2 = 2973.5906).
"""

from __future__ import annotations

import argparse
import importlib.metadata as md
import json
import os
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
COSMO_AUTH = REPO / "authorities/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json"

LIKELIHOODS = {
    "planck_2018_lowl.TT": None,
    "planck_2018_lowl.EE": None,
    "planck_2018_highl_plik.TTTEEE_lite_native": None,
    "planck_2018_lensing.native": None,
    "bicep_keck_2018": None,
    "bao.desi_dr2": None,
    "sn.pantheonplus": None,
}


def check_environment(packages_path: str | None) -> dict:
    versions = {}
    for pkg in ["cobaya", "classy", "numpy", "scipy"]:
        try:
            versions[pkg] = md.version(pkg)
        except Exception:
            versions[pkg] = None
    pkg_dir = Path(packages_path) if packages_path else None
    pkg_exists = bool(pkg_dir and pkg_dir.is_dir())
    return {
        "versions": versions,
        "cobaya_and_classy_installed": bool(versions["cobaya"] and versions["classy"]),
        "packages_path": str(pkg_dir) if pkg_dir else None,
        "packages_path_exists": pkg_exists,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="KANON Tier 4 portable 7-dataset CLASS+Cobaya reproduction")
    parser.add_argument("--packages-path", default=os.environ.get("COBAYA_PACKAGES_PATH"), help="Path to external Cobaya packages/data directory")
    parser.add_argument("--check-only", action="store_true", help="Only verify environment and dataset availability")
    parser.add_argument("--eval-bestfit", action="store_true", help="Evaluate live 7-dataset likelihood at published S135-Z2-EQ best-fit point")
    args = parser.parse_args()

    t0 = time.time()
    print("=" * 78)
    print("TIER 4 — FULL 7-DATASET COSMOLOGICAL LIKELIHOOD REPRODUCTION (CLASS + COBAYA)")
    print("=" * 78)

    auth = json.loads(COSMO_AUTH.read_text())
    env = check_environment(args.packages_path)
    print(f"  Versions: {env['versions']}")
    print(f"  COBAYA_PACKAGES_PATH: {env['packages_path']} (exists={env['packages_path_exists']})")
    print(f"  Authenticated reference chi2_data = {auth['chi2_data_total']:.4f} (Delta chi2 vs LCDM_6p = {auth['Delta_chi2_vs_LCDM_6p']:+.4f})")

    out_dir = REPO / "reproduce/outputs"
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.check_only or not args.eval_bestfit:
        status = "ENV_READY_FOR_LIVE_EVAL" if (env["cobaya_and_classy_installed"] and env["packages_path_exists"]) else "EXTERNAL_COSMOLOGY_DATASETS_REQUIRED"
        report = {
            "tier": "TIER_4_COSMOLOGICAL_LIKELIHOOD_CHECK",
            "status": status,
            "environment": env,
            "reference_authority_chi2_data": auth["chi2_data_total"],
            "reference_authority_Delta_chi2": auth["Delta_chi2_vs_LCDM_6p"],
            "required_likelihoods": list(LIKELIHOODS.keys()),
            "install_hint": "cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE planck_2018_highl_plik.TTTEEE_lite_native planck_2018_lensing.native bicep_keck_2018 bao.desi_dr2 sn.pantheonplus -p /path/to/cobaya_packages",
            "elapsed_s": round(time.time() - t0, 3),
        }
        (out_dir / "tier4_cosmology_check.json").write_text(json.dumps(report, indent=2) + "\n")
        print(f"  [STATUS] {status}")
        if status != "ENV_READY_FOR_LIVE_EVAL":
            print("  [NOTE] Third-party likelihood data are NOT redistributed in this repository.")
            print(f"         Install externally via: {report['install_hint']}")
            print("         Then run: python reproduce/04_reproduce_cosmology_likelihood.py --eval-bestfit --packages-path /path/to/cobaya_packages")
        return

    if not (env["cobaya_and_classy_installed"] and env["packages_path_exists"]):
        raise SystemExit("ERROR: --eval-bestfit requires cobaya, classy, and a valid --packages-path (see REPRODUCIBILITY.md).")

    from cobaya.model import get_model

    fixed = dict(auth["frozen_same_action_inputs"])
    mnu_str = ", ".join(f"{float(x):.6f}" for x in auth["exact_3gen_NO_m_nu_eV"])
    best_pt = dict(auth["best_point"])
    params = dict(fixed)
    params.update({
        "H0": {"prior": {"min": 55.0, "max": 80.0}},
        "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
        "sigma8": None,
    })
    info = {
        "packages_path": env["packages_path"],
        "theory": {
            "classy": {
                "path": "global",
                "ignore_obsolete": True,
                "extra_args": {
                    "Omega_k": 0.0,
                    "k_pivot": 0.05,
                    "non linear": "hmcode",
                    "nonlinear_min_k_max": 25,
                    "l_max_scalars": 2600,
                    "modes": "s,t",
                    "l_max_tensors": 600,
                    "N_ur": 0.00641,
                    "N_ncdm": 3,
                    "m_ncdm": mnu_str,
                    "T_ncdm": "0.71611, 0.71611, 0.71611",
                },
            }
        },
        "likelihood": LIKELIHOODS,
        "params": params,
    }
    model = get_model(info)
    lp = model.logposterior(best_pt)
    chi2_comp = {k: float(-2.0 * v) for k, v in zip(model.likelihood, lp.loglikes)}
    chi2_tot = float(sum(chi2_comp.values()))
    diff = abs(chi2_tot - float(auth["chi2_data_total"]))
    report = {
        "tier": "TIER_4_COSMOLOGICAL_LIKELIHOOD_LIVE_EVAL",
        "chi2_data_total_reproduced": chi2_tot,
        "chi2_data_total_reference": float(auth["chi2_data_total"]),
        "abs_diff_chi2": diff,
        "chi2_components_reproduced": chi2_comp,
        "matched_within_0p05": bool(diff < 0.05),
        "elapsed_s": round(time.time() - t0, 3),
    }
    (out_dir / "tier4_cosmology_live_eval.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"  [LIVE EVAL] chi2_data = {chi2_tot:.4f} (ref = {auth['chi2_data_total']:.4f}, |diff| = {diff:.4e})")
    assert report["matched_within_0p05"]


if __name__ == "__main__":
    main()
