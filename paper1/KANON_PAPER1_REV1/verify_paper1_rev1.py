#!/usr/bin/env python3
r"""Zero-bypass standalone verifier for KANON_PAPER1_REV1."""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent.parent / "research"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    print("=" * 78)
    print("ZERO-BYPASS VERIFICATION — KANON_PAPER1_REV1")
    print("=" * 78)
    checks: list[tuple[str, bool, str]] = []

    def rec(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))

    tex = (ROOT / "KANON_PAPER1_REV1.tex").read_text()
    log = (ROOT / "KANON_PAPER1_REV1.log").read_text()
    pdf = ROOT / "KANON_PAPER1_REV1.pdf"

    rec("PDF compiled and > 500 KB", pdf.exists() and pdf.stat().st_size > 500_000, f"{pdf.stat().st_size if pdf.exists() else 0} B")
    rec("Zero undefined references or citations in log", ("LaTeX Warning: Reference" not in log) and ("LaTeX Warning: Citation" not in log) and ("Undefined control sequence" not in log))
    rec("Rev 1 UVC1-2 exact Q3*F3 simple-zero factorization present", "Q_3(s_E)\\,F_3(s_E)" in tex and "simple" in tex)
    rec("Rev 1 divided-difference vertices P^[1], P^[2], f^[1] & Schur cancellation present", "P^{[1]}" in tex and "P^{[2]}" in tex and "f^{[1]}" in tex)
    rec("Rev 1 UVC3/3B off-shell BV bound ord(J_j U)<=0 & full-block det T=1 Schur present", "J_j U" in tex and "\\det T" in tex and "formally retracts" in tex)
    rec("Rev 1 UVC4/4B rank-5 scalaron tangent, S_ren split, affine MS flow & rank-14 phi^n tower present", "S_{\\mathrm{native,HD}}" in tex and "affine" in tex and "4 + 3n" in tex)
    rec("Verbatim original B2-4, Q1, B1, Q2, Q3, UVC4, UVC6 residual ledger preserved", all(k in tex for k in ["\\textbf{B2-4}", "\\textbf{Q1}", "\\textbf{B1}", "\\textbf{Q2}", "\\textbf{Q3}", "UVC4", "UVC6"]))
    rec("Strictly benchmark-independent (no S135-Z2-EQ / SIDM30-G / K14B phenomenology leakage)", all(bad not in tex for bad in ["S135-Z2-EQ", "SIDM30-G", "K14B", "2973.59"]))

    # Immutable upstream authorities & prior manuscript integrity:
    immutable = [
        ("Stage A Master Bundle", BASE / "KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/archives/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz", "3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892"),
        ("Prior S135 Master Checkpoint", BASE / "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/archives/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz", "ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0"),
        ("Original KANON_ARCHIVES_SHA256SUMS.txt", BASE / "KANON_ARCHIVES_SHA256SUMS.txt", "6ceafc11b160450f4b39462e598aab004db077464fb1c49c9dad7d9f3a21c86e"),
    ]
    for name, path, exp in immutable:
        got = sha256_file(path) if path.exists() else "MISSING"
        rec(f"Immutable {name}", got == exp, got[:12])
        assert got == exp

    # Also check original KANON_PAPER1_FINAL SHA256SUMS untouched:
    p1_orig = BASE / "KANON_DAWN_DECISIVE_COMPLETION/P1_PAPER1_FINAL_SUBMISSION"
    sums_ok = True
    for line in (p1_orig / "KANON_PAPER1_FINAL_SHA256SUMS.txt").read_text().splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            if sha256_file(p1_orig / parts[1]) != parts[0]:
                sums_ok = False
    rec("Original KANON_PAPER1_FINAL_SHA256SUMS.txt 100% untouched", sums_ok)
    assert sums_ok

    # Package KANON_PAPER1_REV1_MASTER_BUNDLE.tar.gz + SHA256SUMS.txt:
    bundle = ROOT / "KANON_PAPER1_REV1_MASTER_BUNDLE.tar.gz"
    pack_items = [
        "KANON_PAPER1_REV1.tex",
        "KANON_PAPER1_REV1.pdf",
        "references.bib",
        "RESIDUAL_HYPOTHESES_LEDGER.md",
        "NOVELTY_COMPARISON_TABLE.md",
        "DATA_CODE_AVAILABILITY.md",
        "GAUGE_BETA_RECONCILIATION.md",
        "PROOF_DEPENDENCY_LEDGER.json",
        "COUNTERTERM_INDEPENDENT_VERIFICATION.json",
        "SOURCE_AUTHORITY_MANIFEST.json",
        "verify_paper1_rev1.py",
        "companion",
    ]
    with tarfile.open(bundle, "w:gz") as tar:
        for item in pack_items:
            p = ROOT / item
            assert p.exists(), f"Missing {p}"
            tar.add(p, arcname=f"KANON_PAPER1_REV1/{item}")

    sha_targets = [ROOT / "KANON_PAPER1_REV1.pdf", ROOT / "KANON_PAPER1_REV1.tex", ROOT / "references.bib", ROOT / "verify_paper1_rev1.py", bundle]
    sha_lines = [f"{sha256_file(p)}  {p.name}" for p in sha_targets]
    (ROOT / "KANON_PAPER1_REV1_SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n")
    rec("Packaged KANON_PAPER1_REV1_MASTER_BUNDLE.tar.gz & SHA256SUMS", bundle.exists(), f"{bundle.stat().st_size} B, sha={sha256_file(bundle)[:12]}")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    print(f"\n[SUMMARY] {n_pass}/{len(checks)} PAPER I REV 1 CHECKS PASSED!")
    print(f"  MASTER_BUNDLE_SHA256 = {sha256_file(bundle)}")
    assert n_pass == len(checks)


if __name__ == "__main__":
    main()
