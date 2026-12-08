# Security, Privacy, and Third-Party Licensing Audit

**Audit Date:** 2026-12-08  
**Scope:** Complete recursive scan of every file in the repository **and** every member inside all nested `.tar.gz` and `.zip` archives (`1,000+` scanned items, programmatically re-verified on every Tier 1 execution via `reproduce/01_verify_archives_and_manuscripts.py`).

## 1. Credentials & Secrets Audit
- **Result:** **PASS (`0` hits)**.
- No API keys, GitHub tokens, AWS keys, SSH/PGP private keys, `rclone` tokens, OAuth secrets, or passwords exist anywhere in top-level files or nested archives.

## 2. Privacy & Machine-Specific Metadata Audit
- **Contact Information:** Only the author's public correspondence email (`unbinder@msn.com`, explicitly listed on the manuscripts and in `CITATION.cff`) appears. No third-party personal data exist.
- **Historical Local Paths:**
  - All **new** portable verification scripts (`reproduce/*.py`, `reproduce/run_all.sh`) contain **zero** hardcoded local machine paths (`/home/...`).
  - The frozen baseline files preserved bit-for-bit in `SHA256SUMS` (`authorities/` legacy scripts and archived READMEs inside `releases/`) retain 34 historical `/home/unbinder/...` documentation/script path references; they are preserved untouched solely for cryptographic archive provenance and are not required by `reproduce/`.

## 3. Third-Party Licensing & Dataset Redistribution Audit
- **Restricted Cosmological Datasets:** **PASS (`0` files redistributed)**. Zero `.fits`, `.clik`, `.dat`, `.csv`, `.mrt`, `.hdf5`, or `.h5` third-party observational dataset files exist anywhere in the repository or nested archives. Tier 4 fetches datasets externally via `cobaya-install` per upstream Planck / BICEP-Keck / DESI / Pantheon+ terms.
- **Excluded Experimental Research:** **PASS (`0` Paper III manuscripts/results included)**. No Paper III (`SIDM30-G`, `K14B`, `K15–K17`, `CB80`) data or results are published in this repository. (The frozen verifier scripts `verify_paper1_rev1.py` and `verify_paper2_rev2.py` contain negative-assertion guard strings verifying absence of those terms in Papers I & II.)

## 4. Repository Visibility & Licensing Posture
- **Repository Visibility:** Remains **PRIVATE** (`git@github.com:KarmirisP/KANON.git`). No public visibility change or remote push is executed without explicit author approval.
- **Software / Manuscript License:** Public license selection (e.g., MIT/Apache-2.0 for code, CC-BY-4.0 for manuscripts) remains pending explicit author approval prior to making the repository public.
