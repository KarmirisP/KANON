#!/usr/bin/env python3
r"""
Package per-deliverable .tar.gz archives, master bundle, and SHA256SUMS.txt
for KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR.
"""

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


def add_paths(tar: tarfile.TarFile, rel_paths: list[str]) -> None:
    for rel in rel_paths:
        p = ROOT / rel
        assert p.exists(), f"Missing path for archive: {p}"
        tar.add(p, arcname=f"KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/{rel}")


def main() -> None:
    per_deliv = [
        (
            "KANON_S135_D1_INDIVIDUAL_HESSIANS_AND_TADPOLE.tar.gz",
            ["results/KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json", "src/s1_individual_hessians_and_tadpole.py"],
        ),
        (
            "KANON_S135_D2_SAME_ACTION_RG_FIXED_POINT.tar.gz",
            ["results/KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json", "src/s2_same_action_rg_fixed_point.py"],
        ),
        (
            "KANON_S135_D3_FULL_VACUUM_AND_PHYSICAL_POLES.tar.gz",
            ["results/KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json", "src/s3_full_vacuum_and_physical_poles.py"],
        ),
        (
            "KANON_S135_D4_WILSON_JORDAN_AND_DM_BOLTZMANN.tar.gz",
            ["results/KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json", "src/s4_wilson_and_jordan_matching.py"],
        ),
        (
            "KANON_S135_D5_FINAL_VERDICT.tar.gz",
            [
                "results/KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json",
                "results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json",
                "src/s5_final_s135_verdict.py",
                "src/s5b_live_cobaya_s135_eq.py",
            ],
        ),
    ]
    archive_files: list[Path] = []
    for name, rels in per_deliv:
        out_p = ARCH / name
        with tarfile.open(out_p, "w:gz") as tar:
            add_paths(tar, rels)
        archive_files.append(out_p)
        print(f"  [PACK] {name} ({out_p.stat().st_size} B)")

    master_name = "KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz"
    master_p = ARCH / master_name
    master_rels = [
        "README.md",
        "results/KANON_S135_INDIVIDUAL_HESSIANS_AND_TADPOLE_AUTHORITY.json",
        "results/KANON_S135_SAME_ACTION_RG_THRESHOLD_FIXED_POINT.json",
        "results/KANON_S135_FULL_VACUUM_AND_PHYSICAL_POLE_AUTHORITY_OR_OBSTRUCTION.json",
        "results/KANON_S135_WILSON_AND_JORDAN_MATCHING_AUTHORITY.json",
        "results/KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json",
        "results/KANON_S135_FINAL_MICROSCOPIC_AND_COSMOLOGY_VERDICT.json",
        "src/s1_individual_hessians_and_tadpole.py",
        "src/s2_same_action_rg_fixed_point.py",
        "src/s3_full_vacuum_and_physical_poles.py",
        "src/s4_wilson_and_jordan_matching.py",
        "src/s5_final_s135_verdict.py",
        "src/s5b_live_cobaya_s135_eq.py",
        "src/verify_s135_same_action_all.py",
        "src/package_s135_archives.py",
        "authorities/KANON_S135_INDIVIDUAL_HESSIAN_AND_COMMON_MATCHING_AUDIT.zip",
        "authorities/KANON_S135_FINAL_SAME_ACTION_CONTINUATION.zip",
    ]
    with tarfile.open(master_p, "w:gz") as tar:
        add_paths(tar, master_rels)
    archive_files.append(master_p)
    print(f"  [PACK] {master_name} ({master_p.stat().st_size} B)")

    lines = [f"{sha256_file(p)}  {p.name}" for p in archive_files]
    (ARCH / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    print("\n[SHA256SUMS.txt]")
    for line in lines:
        print(" ", line)


if __name__ == "__main__":
    main()
