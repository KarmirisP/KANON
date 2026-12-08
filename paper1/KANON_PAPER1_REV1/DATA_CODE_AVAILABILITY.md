# Data and Code Availability Statement

All mathematical derivations, symbolic identities, high-precision numerical cross-checks, and provenance manifests supporting the manuscript **"A Superrenormalizable Quantum Gravity–Matter Framework with Nonresonant Purely Virtual Degrees of Freedom"** are archived in a self-contained, cryptographically authenticated release package.

## 1. Reproducible Computational Companion

- **Primary Verification Script:** `companion/verify_kanon_foundations_all.py`
- **Software Dependencies:** Python $\ge 3.12$, SymPy `1.14.0`, mpmath `1.3.0` (45-digit precision).
- **Execution Command:**
  ```bash
  python3 companion/verify_kanon_foundations_all.py
  ```
- **Outputs:** Independently authenticates 14 recovered archive/authority SHA-256 digests and executes all 7 symbolic and numerical verification blocks (weighted UV power counting & Higgs taxonomy; admissible polynomials, sum rules & coupled Hessians; chiral anomaly cancellation & $Q_2$ endomorphism factorization; distributional threshold lemmas & Hilbert/U45S/RC8 obstructions; general-$N$ EOM-square Yang–Mills Landau-level beta function & $W=4$ Higgs mass residue; curved-space Seeley–DeWitt matter/scalaron counterterms & gravity consistency checks; four-codimension parameter tangent obstruction & $5\times 5$ physical normalization Jacobian), writing `audit/COUNTERTERM_INDEPENDENT_VERIFICATION.json`.

## 2. Preserved Source Authorities and Provenance

- **Central Repository:** `gdrive_user:KANON_RESEARCH_ARCHIVE` (30 entries authenticated via `KANON_ARCHIVES_SHA256SUMS.txt`, plus 3 ASUS worker archives `U45A`, `U48A`, and `Gate03A`).
- **Cryptographic Integrity:** Every recovered archive is preserved read-only and verified via SHA-256 checksums recorded in `audit/SOURCE_AUTHORITY_MANIFEST.json` and the release `SHA256SUMS`.
- **Unrecovered Historical Packages:** Eight historical standalone packages (`U34`, `U40–U41`, `U42–U44G`, `U45S`, `U46G`, `U47`, `U48`, and `RC8_RENORMALIZED_REFERENCE_V1`) are not present in the central archive as standalone tarballs and are explicitly recorded as `NOT_RECOVERED_IN_CENTRAL_ARCHIVE` in `audit/SOURCE_AUTHORITY_MANIFEST.json`. Independent first-principles reconstructions are assigned distinct identifiers (`MF-REC-01` through `MF-REC-06` and `MF-CORR-NR1-01`) and are never presented as the unrecovered historical packages.
- **Immutability of Historical Baselines:** Frozen bare benchmark `RC8_MINIMAL_EXPB_Q2MAJ_V1_ACTION.json` (`45f1f362...9e61`) and `KANON_NR1_SPECIALIZATION_AND_UV_MATCHING.tar.gz` (`1d772f8d...8518`) remain strictly unmodified; the Yang–Mills beta-function correction is issued separately as `audit/GAUGE_BETA_RECONCILIATION.md` (`MF-CORR-NR1-01`).

## 3. Public Archival Upon Publication

Upon formal journal submission and publication authorization by the author, the manuscript LaTeX source, bibliography, computational companion (`verify_kanon_foundations_all.py`), machine-readable proof/verification ledgers, and SHA-256 manifest are structured for immediate deposit in a permanent public repository (e.g., Zenodo / arXiv ancillary files) under an open academic license.
