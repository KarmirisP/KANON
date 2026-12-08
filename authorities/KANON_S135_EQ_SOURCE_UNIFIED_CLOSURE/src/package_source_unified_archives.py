#!/usr/bin/env python3
r"""Package per-module archives, master bundle, and SHA256SUMS.txt for KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE."""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ARCH = ROOT / "archives"
ARCH.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def add_paths(tar: tarfile.TarFile, rels: list[str]) -> None:
    for rel in rels:
        p = ROOT / rel
        assert p.exists(), f"Missing {p}"
        tar.add(p, arcname=f"KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/{rel}")


def main() -> None:
    per_mod = [
        ("KANON_S135_EQ_U1_SPECTRUM_AND_BETAS.tar.gz", ["results/KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json", "src/u1_common_spectrum_and_betas.py"]),
        ("KANON_S135_EQ_U2_AUTHORITATIVE_FUNCTIONAL_AND_RG.tar.gz", ["results/KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json", "src/u2_authoritative_potential_and_rg.py"]),
        ("KANON_S135_EQ_U3_VACUUM_POLES_AND_23ROOT_LEDGER.tar.gz", ["results/KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json", "src/u3_unified_vacuum_poles_and_thresholds.py"]),
        ("KANON_S135_EQ_U4_CONSISTENT_WILSON_JORDAN_RELIC.tar.gz", ["results/KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json", "src/u4_consistent_wilson_jordan_and_relic.py"]),
        ("KANON_S135_EQ_U5_SOURCE_UNIFIED_FINAL_VERDICT.tar.gz", ["results/KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json", "src/u5_final_source_unified_verdict.py"]),
    ]
    arch_files = []
    for name, rels in per_mod:
        out_p = ARCH / name
        with tarfile.open(out_p, "w:gz") as tar:
            add_paths(tar, rels)
        arch_files.append(out_p)
        print(f"  [PACK] {name} ({out_p.stat().st_size} B)")

    master_name = "KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz"
    master_p = ARCH / master_name
    master_rels = [
        "README.md",
        "results/KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json",
        "results/KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json",
        "results/KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json",
        "results/KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json",
        "results/KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json",
        "src/u1_common_spectrum_and_betas.py",
        "src/u2_authoritative_potential_and_rg.py",
        "src/u3_unified_vacuum_poles_and_thresholds.py",
        "src/u4_consistent_wilson_jordan_and_relic.py",
        "src/u5_final_source_unified_verdict.py",
        "src/verify_source_unified_all.py",
        "src/package_source_unified_archives.py",
        "authorities/KANON_S135_EQ_SOURCE_CONSISTENCY_AUDIT.zip",
    ]
    with tarfile.open(master_p, "w:gz") as tar:
        add_paths(tar, master_rels)
    arch_files.append(master_p)
    print(f"  [PACK] {master_name} ({master_p.stat().st_size} B)")

    lines = [f"{sha256_file(p)}  {p.name}" for p in arch_files]
    (ARCH / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    print("\n[SHA256SUMS.txt]")
    for line in lines:
        print(" ", line)


if __name__ == "__main__":
    main()
