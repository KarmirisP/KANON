# KANON

## Factored Decic Gravity and a Coupled Higher-Derivative Quantum Gravity–Matter Framework

KANON is an exploratory four-dimensional, local, covariant, polynomial higher-derivative quantum gravity–matter research framework employing nonresonant purely virtual (fakeon) extra degrees of freedom, with its tenth-order pure-gravity subsector denoted **Factored Decic Gravity (FDG)**.

- **Public Repository:** [`https://github.com/KarmirisP/KANON`](https://github.com/KarmirisP/KANON)
- **Current Reproducibility Release (`v1.1.0` — Papers I–III):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.1.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.1.0) (commit `0ad7628746da890272554c95ef801eaa80a6c94b`, version-specific Zenodo DOI [`10.5281/zenodo.24972188`](https://doi.org/10.5281/zenodo.24972188))
- **Zenodo Concept DOI (resolves to all archived versions):** [`10.5281/zenodo.24968102`](https://doi.org/10.5281/zenodo.24968102)
- **Historical Papers I & II Release (`v1.0.0`, untouched):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.0.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.0.0) (commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`, version-specific Zenodo DOI [`10.5281/zenodo.24968103`](https://doi.org/10.5281/zenodo.24968103) — strictly Papers I & II; not assigned to Paper III).

## Publications Included (`v1.1.0`)

### Final Authorized Manuscripts
- **Paper I (Rev. 2):** *A Superrenormalizable Quantum Gravity--Matter Framework with Nonresonant Purely Virtual Degrees of Freedom* (`paper1/KANON_PAPER1_REV2/`) — universal benchmark-independent mathematical foundations, arXiv source ZIP, confirmed funding/COI/AI disclosures, `122/122` equations identical to Rev. 1.
- **Paper II (Rev. 3):** *KANON-ID1-S135-Z2-EQ: Source-Unified $\mathrm{Spin}(10)$ Realization, Radiative Vacuum, Higher-Derivative Matching, and Observational Cosmology* (`paper2/KANON_PAPER2_REV3/`) — conditional matched perturbative $\mathrm{Spin}(10)$ realization, arXiv source ZIP, confirmed funding/COI/AI disclosures, `17/17` equations identical to Rev. 2.
- **Paper III (Rev. 1):** *Charge-Balanced Asymmetric Self-Interacting Dark Matter in the KANON Framework: Microscopic Realization, Cosmology and Galactic Dynamics* (`paper3/KANON_PAPER3_REV1/`) — calibrated EFT mixed-DM extension (`KANON-CB80`: 80% asymmetric SIDM + 20% PeV CDM), `CB7` radiative-stability audit (`PARTIAL_YUKAWA_SECTOR_IMPROVEMENT_WITH_UNRESOLVED_THRESHOLDS`), native `CLASS v3.2.3` ETHOS + live 7-dataset `Cobaya` cosmology, and locked pre-registered external galactic validation (`CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS`).

### Preserved Frozen Baselines (Untouched)
- **Paper I (Rev. 1):** `paper1/KANON_PAPER1_REV1/` (`v1.0.0` baseline, authenticated in `SHA256SUMS`).
- **Paper II (Rev. 2):** `paper2/KANON_PAPER2_REV2/` (`v1.0.0` baseline, authenticated in `SHA256SUMS`).
- **Paper III (Rev. 0):** `paper3/manuscript/` (preserved initial campaign build).

> **Epistemic Posture:** Paper II (`KANON-ID1-S135-Z2-EQ`) is strictly a **conditional matched perturbative benchmark**, and Paper III (`KANON-CB80`) is strictly a **conditional calibrated EFT extension with mixed empirical results**. Unconditional UV completion, complete radiative naturalness, and journal acceptance are not claimed.

## Repository Structure

- `paper1/`: Frozen Paper I (Rev. 1) baseline and final authorized Paper I (Rev. 2) PDF + arXiv source ZIP.
- `paper2/`: Frozen Paper II (Rev. 2) baseline and final authorized Paper II (Rev. 3) PDF + arXiv source ZIP.
- `paper3/`: Paper III (`KANON_PAPER3_REV1/` + preserved `manuscript/` Rev. 0), locked pre-registration (`preregistration/PAPER3_PREREGISTRATION.json`, SHA-256 `e1d9fdb9...`), authenticated JSON results (`P1A`, `CB7`, `P3A`, `P3B_E`, `P4`, `P5`), `CB6D` two-component gravothermal solver + Numerov transport cache (`src/`), and portable isolated verifier (`reproduce/verify_paper3_portable.py`).
- `authorities/` & `releases/`: Preserved Papers I & II authenticated Stage A and recovered standalone foundations authorities.
- `reproduce/`: Portable four-tier Papers I & II verification and recomputation suite (zero hardcoded local paths).
- `CLAIM_TO_EVIDENCE_LEDGER.json`: Machine-readable claim-to-evidence ledger across Papers I, II, and III (`v1.1.0`).
- `REPRODUCIBILITY.md`, `DATA_CODE_AVAILABILITY.md`, `AI_USE_AND_VALIDATION.md`, `DECLARATIONS_FUNDING_AND_COI.md`, `LICENSING.md`, `SECURITY_AND_LICENSING_AUDIT.md`.
- `SHA256SUMS`, `SHA256SUMS_RELEASE.txt`, `SHA256SUMS_ADMIN_REV.txt`, `SHA256SUMS_V1_1_0.txt`.

## Quick Verification

```bash
# 1. Verify frozen v1.0.0 baseline (54/54) & v1.1.0 integrity manifests
sha256sum -c SHA256SUMS
sha256sum -c SHA256SUMS_V1_1_0.txt

# 2. Run Papers I & II portable verification suite (Tiers 1–3 + Tier 4 check)
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements-core.txt
PYTHON=.venv/bin/python bash reproduce/run_all.sh

# 3. Run Paper III portable verification suite (T1–T6)
pip install -r paper3/requirements_paper3.txt
python paper3/reproduce/verify_paper3_portable.py
```

## Open Obligations, Limitations & Funding / COI

- **Paper I open/conditional obligations:** **B1**, **B2-4**, **Q1**, **Q2**, **Q3**, exhaustive **UVC4** essential BV quotient, and **UVC6**.
- **Paper II Stage A limitations:** **L1**–**L8**.
- **Paper III limitations:** **CB6-L1**–**L10**, **CB7-L1**–**L3**, **EMP-L1**–**L6**, and **COSMO-L1**–**L2** (verdict: `CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS`).
- **Funding:** This research received no external funding.
- **Competing Interests:** The author declares no competing financial or non-financial interests.
