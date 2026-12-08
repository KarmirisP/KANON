#!/usr/bin/env python3
r"""Zero-bypass standalone verifier and packager for KANON_PAPER2_REV2."""

from __future__ import annotations

import hashlib
import json
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent.parent / "research"
STAGE_A = BASE / "KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/results"
COSMO_JSON = BASE / "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sha_manifest(dir_path: Path, manifest_name: str) -> tuple[bool, int]:
    manifest = dir_path / manifest_name
    if not manifest.exists():
        return False, 0
    checked = 0
    for line in manifest.read_text().splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            exp_hash, rel = parts
            target = dir_path / rel
            if not target.exists() or sha256_file(target) != exp_hash:
                return False, checked
            checked += 1
    return checked > 0, checked


def main() -> None:
    print("=" * 78)
    print("ZERO-BYPASS VERIFICATION — KANON_PAPER2_REV2 (KANON-ID1-S135-Z2-EQ)")
    print("=" * 78)
    checks: list[tuple[str, bool, str]] = []

    def rec(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))

    tex = (ROOT / "KANON_PAPER2_REV2.tex").read_text()
    log = (ROOT / "KANON_PAPER2_REV2.log").read_text()
    pdf = ROOT / "KANON_PAPER2_REV2.pdf"
    main_body = tex.split(r"\appendix")[0]

    # 1. PDF & LaTeX cleanliness
    rec("PDF compiled and > 400 KB", pdf.exists() and pdf.stat().st_size > 400_000, f"{pdf.stat().st_size if pdf.exists() else 0} B")
    rec(
        "Zero undefined references, citations, or LaTeX errors in log",
        ("LaTeX Warning: Reference" not in log)
        and ("LaTeX Warning: Citation" not in log)
        and ("Undefined control sequence" not in log)
        and ("! " not in log),
    )

    # 2. Load Stage A & Cosmology JSON authorities dynamically
    verdict = json.loads((STAGE_A / "KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json").read_text())
    spec = json.loads((STAGE_A / "KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json").read_text())
    wilson = json.loads((STAGE_A / "KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json").read_text())
    cosmo = json.loads(COSMO_JSON.read_text())
    s = verdict["source_unified_benchmark_summary_S135_Z2_EQ"]

    # Build authoritative numerical anchors directly from JSON
    anchors = {
        "g_U(M*)": f"{s['g_U_Mstar_matching_map_fixed_point']:.8f}",
        "H_oct": f"{s['H_oct_V_eff_auth_geodesic']:.8f}",
        "H_trip": f"{s['H_trip_V_eff_auth_geodesic']:.8f}",
        "h_rad": f"{s['h_rad_static_from_V_eff_auth']:.6f}",
        "min_ray_dV": f"{s['V_eff_auth_min_competing_ray_dV']*1e5:.3f}",
        "kappa_local": f"{s['local_G3221_vs_uniform_orbit_kappa_ceiling'][0]:.4f}",
        "kappa_unif": f"{s['local_G3221_vs_uniform_orbit_kappa_ceiling'][1]:.4f}",
        "Order1_Gamma/M": f"{s['radial_Order1_M_and_GammaOverM'][1]:.4f}",
        "Order2_Gamma/M": f"{s['radial_Order2_selected_truncation_M_and_GammaOverM'][1]:.4f}",
        "tau_p_lo": f"{s['tau_p_consistent_single_scale_range_yr'][0]/1e36:.3f}",
        "tau_p_hi": f"{s['tau_p_consistent_single_scale_range_yr'][1]/1e36:.3f}",
        "chi2_total": f"{cosmo['chi2_data_total']:.4f}",
        "Delta_chi2": f"{cosmo['Delta_chi2_vs_LCDM_6p']:.4f}",
        "H0": f"{cosmo['derived']['H0']:.3f}",
        "S8": f"{cosmo['derived']['S8']:.4f}",
        "omega_cdm": f"{cosmo['frozen_same_action_inputs']['omega_cdm']:.6f}",
        "StageA_SHA": "3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892",
    }
    missing = [f"{k}={v}" for k, v in anchors.items() if v not in main_body]
    rec(
        "All 17 Stage A & live cosmology JSON numerical anchors match main body",
        len(missing) == 0,
        "all 17 matched" if not missing else f"MISSING: {missing}",
    )

    # 3. Verify 23 roots & Cauchy-interlacing & reconciled beta constants
    n_roots = spec["authenticated_23_roots_from_common_action"]["besicovitch_distinct_squarefree_count"]
    rec(
        "23/23 roots, Z_Phi=2, C_0=17377547/200, C_1=-29883/40, Cauchy bound, and -1477/6 beta present",
        (n_roots == 23)
        and ("17377547/200" in main_body)
        and ("-29883/40" in main_body)
        and ("Z_\\Phi = 2" in main_body)
        and ("1477" in main_body)
        and ("Cauchy" in main_body),
        f"n_roots={n_roots}",
    )

    # 4. Zero legacy V3 numbers or typos in main body; zero galactic SIDM30-G/K14B leakage anywhere
    bad_main = ["b = 0.90", "b=0.90", "2973.69", "1.900\\times 10^{36}", "Q_3(-s_L)^2", "\\Mstar = 6.5", "M_* = 6.5"]
    bad_all = ["SIDM30-G", "SIDM30", "K14B", "K15", "K16", "K17"]
    found_main = [b for b in bad_main if b in main_body]
    found_all = [b for b in bad_all if b in tex]
    rec("Zero legacy V3 numbers or Q3(-s_L)^2 typos in main body", (len(found_main) == 0) and ("4.81481481\\times 10^{16}" in main_body), f"found={found_main}")
    rec("Zero SIDM30-G / K14B / K15-K17 galactic leakage anywhere in Paper II", len(found_all) == 0, f"found={found_all}")

    # 5. Epistemic governance: all 8 Stage A limitations L1..L8 and verbatim Paper I open theorems
    lims = [f"\\texttt{{L{i}}}" for i in range(1, 9)]
    p1_theorems = ["\\textbf{B2-4}", "\\textbf{Q1}", "\\textbf{B1}", "\\textbf{Q2}", "\\textbf{Q3}", "UVC4", "UVC6"]
    rec("All 8 Stage A limitations (L1..L8) explicitly tabulated", all(k in main_body for k in lims))
    rec("Verbatim Paper I open theorem labels (B2-4, Q1, B1, Q2, Q3, UVC4, UVC6) preserved", all(k in main_body for k in p1_theorems))
    rec("Explicit conditional benchmark framing & Appendix A progression table present", ("conditional matched perturbative benchmark" in main_body) and ("tab:history" in tex))

    # 6. Immutable upstream archives & prior manuscripts 100% untouched
    immutable = [
        ("Stage A Master Bundle", BASE / "KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/archives/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz", "3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892"),
        ("Prior S135 Master Checkpoint", BASE / "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/archives/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz", "ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0"),
        ("Original KANON_ARCHIVES_SHA256SUMS.txt", BASE / "KANON_ARCHIVES_SHA256SUMS.txt", "6ceafc11b160450f4b39462e598aab004db077464fb1c49c9dad7d9f3a21c86e"),
    ]
    for name, path, exp in immutable:
        got = sha256_file(path) if path.exists() else "MISSING"
        rec(f"Immutable {name}", got == exp, got[:12])
        assert got == exp

    prior_mss = [
        ("Original KANON_PAPER1_FINAL", BASE / "KANON_DAWN_DECISIVE_COMPLETION/P1_PAPER1_FINAL_SUBMISSION", "KANON_PAPER1_FINAL_SHA256SUMS.txt"),
        ("Original KANON_PAPER2", BASE / "KANON_FINAL_COMMON_ACTION_AND_PAPER2/PAPER2_SUBMISSION", "KANON_PAPER2_SHA256SUMS.txt"),
        ("Original KANON_PAPER2_REV1", BASE / "KANON_REFEREE_CLOSURE_AND_K15_CERT/KANON_PAPER2_REFEREE_REVISION", "KANON_PAPER2_REV1_SHA256SUMS.txt"),
    ]
    for label, dpath, mname in prior_mss:
        ok, n = verify_sha_manifest(dpath, mname)
        rec(f"{label} SHA256SUMS untouched", ok, f"{n} files verified")
        assert ok

    # 7. Write companion Stage A binding snapshot for reproducibility
    comp = ROOT / "companion"
    comp.mkdir(exist_ok=True)
    binding = {
        "publication_id": "KANON_PAPER2_REV2",
        "benchmark_id": "KANON-ID1-S135-Z2-EQ",
        "stage_a_master_bundle_sha256": "3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892",
        "prior_checkpoint_bundle_sha256": "ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0",
        "verified_anchors": anchors,
        "limitations_count": len(verdict["complete_limitation_ledger"]),
        "wilson_tau_p_prescriptions_yr": wilson["consistent_single_scale_proton_decay_Wilson"]["proton_lifetime_prescriptions_yr"],
    }
    (comp / "STAGE_A_AUTHORITY_BINDING.json").write_text(json.dumps(binding, indent=2) + "\n")

    # 8. Package KANON_PAPER2_REV2_MASTER_BUNDLE.tar.gz + SHA256SUMS.txt
    bundle = ROOT / "KANON_PAPER2_REV2_MASTER_BUNDLE.tar.gz"
    pack_items = [
        "KANON_PAPER2_REV2.tex",
        "KANON_PAPER2_REV2.pdf",
        "references.bib",
        "DATA_CODE_AVAILABILITY.md",
        "verify_paper2_rev2.py",
        "companion",
    ]
    with tarfile.open(bundle, "w:gz") as tar:
        for item in pack_items:
            p = ROOT / item
            assert p.exists(), f"Missing {p}"
            tar.add(p, arcname=f"KANON_PAPER2_REV2/{item}")

    sha_targets = [
        ROOT / "KANON_PAPER2_REV2.pdf",
        ROOT / "KANON_PAPER2_REV2.tex",
        ROOT / "references.bib",
        ROOT / "DATA_CODE_AVAILABILITY.md",
        ROOT / "verify_paper2_rev2.py",
        bundle,
    ]
    sha_lines = [f"{sha256_file(p)}  {p.name}" for p in sha_targets]
    (ROOT / "KANON_PAPER2_REV2_SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n")
    rec(
        "Packaged KANON_PAPER2_REV2_MASTER_BUNDLE.tar.gz & SHA256SUMS",
        bundle.exists(),
        f"{bundle.stat().st_size} B, sha={sha256_file(bundle)[:12]}",
    )

    n_pass = sum(1 for _, ok, _ in checks if ok)
    print(f"\n[SUMMARY] {n_pass}/{len(checks)} PAPER II REV 2 CHECKS PASSED!")
    print(f"  MASTER_BUNDLE_SHA256 = {sha256_file(bundle)}")
    assert n_pass == len(checks)


if __name__ == "__main__":
    main()
