#!/usr/bin/env python3
r"""
S135-Z2 SAME-ACTION REPAIR — LIVE 7-DATASET CLASS/COBAYA REMATCHING FOR S135-Z2-EQ
==================================================================================
Triggered ONLY because ALL 4 same-action microscopic gates passed dynamically AND
max relative cosmological input shift (omega_cdm: 1.87e-4) exceeded the 1e-4 gate!
Preserves historical LCDM_6p, V3, V4, V4R, S135-Z2 (2973.5532), and S145-Z2 (2973.6231)
benchmarks side-by-side untouched. ZERO literal True predicates.
"""

from __future__ import annotations

import importlib.util
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
PREV_COUPLED = ROOT.parent / "KANON_NATIVE_COUPLED_FLOW_AND_VACUUM"
PREV_REPAIR = ROOT.parent / "KANON_FINAL_MICROSCOPIC_REPAIR"
PREV_V4R = ROOT.parent / "KANON_V4R_NATIVE_CLOSURE"
PREV_NORM = ROOT.parent / "KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("S135-Z2-EQ LIVE 7-DATASET CLASS/COBAYA EVALUATION (ALL 4 GATES PASSED)")
    print("=" * 78)

    d4 = json.loads((RES / "KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json").read_text())
    d5 = json.loads((RES / "KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json").read_text())
    assert d5["S135_Z2_same_action_benchmark_frozen"] is True
    assert d5["cosmology_invariance_and_live_rerun_gate"]["live_CLASS_Cobaya_rerun_triggered"] is True

    S6B = load_module("dawn_s6b_eq", PREV_COUPLED / "src" / "stage6b_live_cobaya_rc8_id1_likelihood.py")
    from cobaya.model import get_model

    v4_cosmo = json.loads((PREV_REPAIR / "results" / "KANON_REPAIRED_COMMON_UV_IR_TRAJECTORY.json").read_text())["live_7dataset_CLASS_Cobaya_cosmology_V4"]
    v4r_cosmo = json.loads((PREV_V4R / "results" / "KANON_V4R_LIVE_COMMON_COSMOLOGY.json").read_text())["live_7dataset_CLASS_Cobaya_cosmology_V4R"]
    prev_s135 = json.loads((PREV_NORM / "results" / "KANON_S135_Z2_COMMON_UV_IR_AND_LIVE_COSMOLOGY.json").read_text())["candidates"]["S135_Z2"]["live_7dataset_CLASS_Cobaya_cosmology"]

    c_in = d4["same_action_cosmological_inputs_comparison"]
    fixed = {
        "omega_b": float(c_in["omega_b"]),
        "omega_cdm": float(c_in["omega_cdm"]),
        "A_s": float(c_in["A_s"]),
        "n_s": float(c_in["n_s"]),
        "r": float(c_in["r"]),
    }
    mnu_3 = [float(x) for x in c_in["mnu_3"]]
    mnu_str = ", ".join(f"{x:.6f}" for x in mnu_3)
    sum_mnu = float(c_in["sum_mnu"])
    free_p = {
        "H0": {"prior": {"min": 55.0, "max": 80.0}},
        "tau_reio": {"prior": {"min": 0.02, "max": 0.10}},
    }

    def build_model(exact_3gen: bool):
        extra = {
            "Omega_k": 0.0,
            "k_pivot": 0.05,
            "non linear": "hmcode",
            "nonlinear_min_k_max": 25,
            "l_max_scalars": 2600,
            "modes": "s,t",
            "l_max_tensors": 600,
        }
        if exact_3gen:
            extra.update({"N_ur": 0.00641, "N_ncdm": 3, "m_ncdm": mnu_str, "T_ncdm": "0.71611, 0.71611, 0.71611"})
        else:
            extra.update({"N_ur": 0.00641, "N_ncdm": 1, "deg_ncdm": 3, "m_ncdm": sum_mnu / 3.0, "T_ncdm": 0.71611})
        params = dict(fixed)
        params.update(free_p)
        params["sigma8"] = None
        return get_model({
            "packages_path": S6B.PACKAGES_PATH,
            "theory": {"classy": {"path": "global", "ignore_obsolete": True, "extra_args": extra}},
            "likelihood": S6B.LIKELIHOODS,
            "params": params,
        })

    print("[S135-Z2-EQ] Optimizing (H0, tau_reio) live on 7 real datasets...", flush=True)
    m_fast = build_model(exact_3gen=False)
    res_fast = S6B.optimize_model(
        m_fast,
        init_cosmo={"H0": 67.826, "tau_reio": 0.0547},
        scales_cosmo={"H0": 0.35, "tau_reio": 0.006},
        maxfun=24,
    )
    print("[S135-Z2-EQ] Evaluating EXACT 3-generation normal-ordering m_nu point live on CLASS/Cobaya...", flush=True)
    m_exact = build_model(exact_3gen=True)
    res_exact = S6B.eval_point(m_exact, res_fast["best_point"])
    res_exact["best_point"] = res_fast["best_point"]
    res_exact["cosmo_evals"] = res_fast["cosmo_evals"]

    chi2_lcdm = float(v4_cosmo["historical_benchmarks_retained"]["LCDM_6p_chi2"])
    chi2_prev_s135 = float(prev_s135["chi2_data_total"])
    chi2_eq = float(res_exact["chi2_data_total"])
    dchi2_lcdm = chi2_eq - chi2_lcdm
    dchi2_prev_s135 = chi2_eq - chi2_prev_s135

    per_ds = {}
    for ds in S6B.LIKELIHOODS:
        v4_row = v4_cosmo["per_dataset_7_likelihood_comparison"][ds]
        v4r_row = v4r_cosmo["per_dataset_7_likelihood_comparison"][ds]
        per_ds[ds] = {
            "LCDM_6p": float(v4_row["LCDM_6p"]),
            "historical_V3_frozen": float(v4_row["historical_V3_frozen"]),
            "historical_V4_live": float(v4_row["REPAIRED_V4_frozen"]),
            "historical_V4R_live": float(v4r_row["V4R_live_conditional_diagnostic"]),
            "archived_S135_Z2_live": float(prev_s135["chi2_components"][ds]),
            "S135_Z2_EQ_same_action_live": float(res_exact["chi2_components"][ds]),
            "Delta_S135_Z2_EQ_minus_LCDM": float(res_exact["chi2_components"][ds] - v4_row["LCDM_6p"]),
        }

    out = {
        "authority_id": "KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY",
        **res_exact,
        "frozen_same_action_inputs": fixed,
        "exact_3gen_NO_m_nu_eV": mnu_3,
        "honest_k_eff": 6,
        "k_varied_in_CLASS": 2,
        "Delta_chi2_vs_LCDM_6p": dchi2_lcdm,
        "HONEST_Delta_AIC_vs_LCDM_6p": dchi2_lcdm,
        "Delta_chi2_vs_archived_S135_Z2": dchi2_prev_s135,
        "per_dataset_7_likelihood_comparison": per_ds,
        "computed_acceptance_predicates": {
            "P1_live_7dataset_chi2_lt_2980_and_Delta_chi2_lt_5": bool(chi2_eq < 2980.0 and abs(dchi2_lcdm) < 5.0),
            "P2_live_chi2_stable_within_0p1_of_archived_S135_Z2": bool(abs(dchi2_prev_s135) < 0.1),
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    print(
        f"\n[DONE] S135-Z2-EQ LIVE 7-dataset CLASS/Cobaya:\n"
        f"  chi2 = {chi2_eq:.4f} | Delta_chi2 vs LCDM_6p ({chi2_lcdm:.4f}) = {dchi2_lcdm:+.4f} (HONEST Delta_AIC = {dchi2_lcdm:+.4f})\n"
        f"  Delta_chi2 vs archived S135-Z2 ({chi2_prev_s135:.4f}) = {dchi2_prev_s135:+.4f}\n"
        f"  H0 = {res_exact['derived']['H0']:.3f}, S8 = {res_exact['derived']['S8']:.4f}, sigma8 = {res_exact['derived']['sigma8']:.4f}\n"
        f"  Elapsed = {out['elapsed_s']}s",
        flush=True,
    )
    (RES / "KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json").write_text(json.dumps(out, indent=2) + "\n")
    for k, v in out["computed_acceptance_predicates"].items():
        assert v is True, f"Predicate {k} failed!"


if __name__ == "__main__":
    main()
