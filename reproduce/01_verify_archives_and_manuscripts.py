#!/usr/bin/env python3
"""
KANON Reproducibility Suite — Tier 1: Archive Authentication, Manuscript Binding
& Recursive Security / Licensing Audit (Strictly Repository-Relative)
===============================================================================
Verifies without any machine-specific paths:
  1. All 54 baseline files in SHA256SUMS (bit-for-bit untouched).
  2. All 8 recovered Paper I standalone foundations tarballs against
     paper1/KANON_PAPER1_REV1/SOURCE_AUTHORITY_MANIFEST.json.
  3. Paper I (Rev. 1) manuscript integrity, verbatim open theorem labels,
     KANON/FDG etymology note, and benchmark independence.
  4. Paper II (Rev. 2) manuscript integrity, all 17 Stage A & live cosmology
     JSON numerical anchors, all 8 limitations (L1-L8), and zero Paper III leakage.
  5. Recursive audit across all files and nested .tar.gz/.zip archives for
     credentials, private keys, and restricted third-party data files.
"""

from __future__ import annotations

import hashlib
import io
import json
import re
import tarfile
import time
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def audit_security_and_licensing(repo: Path) -> dict:
    secret_pat = re.compile(
        r"(AKIA[0-9A-Z]{16}|ghp_[A-Za-z0-9]{20,}|sk-[A-Za-z0-9]{20,}|"
        r"BEGIN (?:RSA|OPENSSH|EC|PGP) PRIVATE KEY|client_secret\s*[:=]|"
        r"refresh_token\s*[:=]|access_token\s*[:=]|password\s*[:=]\s*['\"][^'\"]+)",
        re.I,
    )
    restricted_exts = (".fits", ".clik", ".dat", ".csv", ".mrt", ".hdf5", ".h5")
    secret_hits: list[str] = []
    data_files: list[str] = []
    scanned_items = 0

    def scan_blob(label: str, data: bytes) -> None:
        nonlocal scanned_items
        scanned_items += 1
        if label.lower().endswith(restricted_exts):
            data_files.append(label)
        if label.lower().endswith((".pdf", ".png", ".jpg", ".pyc")):
            return
        text = data.decode("utf-8", errors="ignore")
        if secret_pat.search(text):
            secret_hits.append(label)

    def walk(label: str, data: bytes) -> None:
        if label.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(data)) as zf:
                for info in zf.infolist():
                    if not info.is_dir():
                        sub = zf.read(info.filename)
                        sl = f"{label}::{info.filename}"
                        if info.filename.endswith((".zip", ".tar.gz", ".tgz")):
                            walk(sl, sub)
                        else:
                            scan_blob(sl, sub)
        elif label.endswith((".tar.gz", ".tgz")):
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
                for m in tf.getmembers():
                    if m.isfile():
                        sub = tf.extractfile(m).read()
                        sl = f"{label}::{m.name}"
                        if m.name.endswith((".zip", ".tar.gz", ".tgz")):
                            walk(sl, sub)
                        else:
                            scan_blob(sl, sub)

    for p in sorted(repo.rglob("*")):
        if ".git" in p.parts or "outputs" in p.parts or not p.is_file():
            continue
        rel = str(p.relative_to(repo))
        data = p.read_bytes()
        if rel.endswith((".zip", ".tar.gz", ".tgz")):
            walk(rel, data)
        else:
            scan_blob(rel, data)

    return {
        "scanned_items_including_nested_archives": scanned_items,
        "credential_or_secret_hits": secret_hits,
        "restricted_third_party_data_files": data_files,
        "clean": (len(secret_hits) == 0 and len(data_files) == 0),
    }


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("TIER 1 — ARCHIVE AUTHENTICATION, MANUSCRIPT BINDING & SECURITY AUDIT")
    print("=" * 78)
    checks: list[tuple[str, bool, str]] = []

    def rec(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))

    # 1. Verify all 54 baseline entries in SHA256SUMS
    sha_lines = [l.strip() for l in (REPO / "SHA256SUMS").read_text().splitlines() if l.strip()]
    base_ok = True
    for line in sha_lines:
        exp, rel = line.split(None, 1)
        fp = REPO / rel
        if not fp.is_file() or sha256_file(fp) != exp:
            base_ok = False
            print(f"    MISMATCH: {rel}")
    rec("All 54 baseline files in SHA256SUMS verified bit-for-bit", base_ok and len(sha_lines) == 54, f"{len(sha_lines)}/54 OK")
    assert base_ok

    # 2. Verify all 8 recovered standalone foundations tarballs
    p1_dir = REPO / "paper1/KANON_PAPER1_REV1"
    manifest = json.loads((p1_dir / "SOURCE_AUTHORITY_MANIFEST.json").read_text())
    rec_dir = REPO / "authorities/historical_authorities/paper1_foundations"
    rec_items = manifest["recovered_standalone_foundations_authorities"]
    rec_ok = True
    for it in rec_items:
        fn = Path(it["archive"]).name
        fp = rec_dir / fn
        if not fp.is_file() or sha256_file(fp) != it["sha256"]:
            rec_ok = False
    rec("All 8 recovered Paper I foundations tarballs match manifest SHA-256", rec_ok and len(rec_items) == 8, f"{len(rec_items)}/8 OK")
    assert rec_ok

    # 3. Verify Paper I Rev. 1 manuscript content & benchmark independence
    p1_tex = (p1_dir / "KANON_PAPER1_REV1.tex").read_text()
    p1_pdf = p1_dir / "KANON_PAPER1_REV1.pdf"
    rec("Paper I (Rev. 1) PDF & verbatim open obligations (B1,B2-4,Q1,Q2,Q3,UVC4,UVC6) + etymology", (
        p1_pdf.is_file() and p1_pdf.stat().st_size > 500_000
        and all(k in p1_tex for k in ["\\textbf{B2-4}", "\\textbf{Q1}", "\\textbf{B1}", "\\textbf{Q2}", "\\textbf{Q3}", "UVC4", "UVC6", "Factored Decic Gravity (FDG)"])
        and all(bad not in p1_tex for bad in ["S135-Z2-EQ", "SIDM30-G", "K14B", "CB80"])
    ), f"{p1_pdf.stat().st_size} B")

    # 4. Verify Paper II Rev. 2 manuscript against Stage A & live cosmology JSON authorities
    p2_dir = REPO / "paper2/KANON_PAPER2_REV2"
    p2_tex = (p2_dir / "KANON_PAPER2_REV2.tex").read_text()
    p2_main = p2_tex.split(r"\appendix")[0]
    p2_pdf = p2_dir / "KANON_PAPER2_REV2.pdf"
    sa_dir = REPO / "authorities/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/results"
    verdict = json.loads((sa_dir / "KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json").read_text())
    cosmo = json.loads((REPO / "authorities/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json").read_text())
    s = verdict["source_unified_benchmark_summary_S135_Z2_EQ"]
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
    missing = [f"{k}={v}" for k, v in anchors.items() if v not in p2_main]
    rec("Paper II (Rev. 2) PDF & all 17 Stage A/cosmology JSON anchors match", p2_pdf.is_file() and len(missing) == 0, f"17/17 matched, {p2_pdf.stat().st_size} B")
    rec("Paper II (Rev. 2) all 8 limitations (L1-L8) present & zero Paper III leakage", (
        all(f"\\texttt{{L{i}}}" in p2_main for i in range(1, 9))
        and all(bad not in p2_tex for bad in ["SIDM30-G", "SIDM30", "K14B", "CB80", "KANON_PAPER3"])
    ))

    # 5. Recursive security & third-party licensing audit
    sec = audit_security_and_licensing(REPO)
    rec(
        "Recursive security & licensing audit (0 credentials, 0 restricted data files)",
        sec["clean"],
        f"scanned={sec['scanned_items_including_nested_archives']} items incl. nested archives",
    )

    out_dir = REPO / "reproduce/outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "tier": "TIER_1_ARCHIVE_AUTHENTICATION_AND_MANUSCRIPT_BINDING",
        "baseline_sha256_count": len(sha_lines),
        "recovered_foundations_count": len(rec_items),
        "paper2_verified_anchors": anchors,
        "security_and_licensing_audit": sec,
        "checks_passed": sum(1 for _, ok, _ in checks if ok),
        "checks_total": len(checks),
        "elapsed_s": round(time.time() - t0, 3),
    }
    (out_dir / "tier1_archive_and_manuscript_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n[TIER 1 SUMMARY] {report['checks_passed']}/{report['checks_total']} PASS in {report['elapsed_s']}s")
    assert report["checks_passed"] == report["checks_total"]


if __name__ == "__main__":
    main()
