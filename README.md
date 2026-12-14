# KANON — Publication Release v1.1.5 (Paper I REV6 Mathematical Corrections)

| Paper | Current revision | Manuscript | LaTeX source |
|---|---|---|---|
| I — Quantum Gravity | REV6 | [PDF](paper1/KANON_PAPER1_REV6/PAPER1_REV6.pdf) | [ZIP](publications/v1.1.5/PAPER1_REV6_LATEX_SOURCE.zip) |
| II — Spin(10) Unification | REV6 (unchanged) | [PDF](paper2/KANON_PAPER2_REV6/KANON_PAPER2_REV6.pdf) | [ZIP](publications/v1.1.2/KANON_PAPER2_REV6_ARXIV_SOURCE.zip) |
| III — Dark Matter | Final REV4.1 (unchanged) | [PDF](paper3/KANON_PAPER3_FINAL/KANON_PAPER3_FINAL.pdf) | [ZIP](paper3/KANON_PAPER3_FINAL/KANON_PAPER3_FINAL_LATEX.zip) |

This release (`v1.1.5`) publishes the mathematically revised Paper I REV6 and its independent verification suite (`publications/v1.1.5/`), incorporating corrections to the Lorentzian propagator sign, native EOM-square theorem scope, nonresonance conditions, decay-manifold compactness, sunrise topology, correlated fakeon continuation, and essential operator classification. Paper II REV6 (including all `v1.1.2` supplementary links), Paper III final REV4.1, and all earlier historical revisions (`paper1/KANON_PAPER1_REV5/`, `v1.1.4` https://doi.org/10.5281/zenodo.25136569, `v1.1.2` https://doi.org/10.5281/zenodo.25047901, Paper III https://doi.org/10.5281/zenodo.25115514) are preserved unchanged.

Verify the `v1.1.5` Paper I REV6 manuscript, LaTeX source, verification evidence, and metadata with `sha256sum -c SHA256SUMS_V1_1_5.txt` (and `v1.1.4` files with `sha256sum -c SHA256SUMS_V1_1_4.txt`). See [Paper I REV6 mathematical correction ledger and verification evidence](publications/v1.1.5/), [Papers I and II v1.1.2 correction evidence](publications/v1.1.2/), and [Paper III reproducibility notes](paper3/KANON_PAPER3_FINAL/README.md).

The release constitutes internal mathematical and computational verification, not independent human peer review or unconditional UV completion. Paper IV is excluded. Third-party material retains its original terms.

---

## Historical repository documentation

The following material describes earlier releases and is preserved for provenance.

# KANON

## Factored Decic Gravity and a Coupled Higher-Derivative Quantum Gravity–Matter Framework

KANON is an exploratory four-dimensional, local, covariant, polynomial higher-derivative quantum gravity–matter research framework employing nonresonant purely virtual (fakeon) extra degrees of freedom, with its tenth-order pure-gravity subsector denoted **Factored Decic Gravity (FDG)**.

- **Public Repository:** [`https://github.com/KarmirisP/KANON`](https://github.com/KarmirisP/KANON)
- **Pre-Submission Release (`v1.1.1` — Academic & Scientific Pre-Submission Revision):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.1.1`](https://github.com/KarmirisP/KANON/releases/tag/v1.1.1) (12 pt academic editions of Papers I–III incorporating referee-readability cleanup and pre-submission mathematical/source-correspondence corrections; see `editorial_v1_1_1/` and `editorial_v1_1_1_scientific/`).
- **Computational Archive Release (`v1.1.0` — Papers I–III, untouched):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.1.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.1.0) (commit `0ad7628746da890272554c95ef801eaa80a6c94b`, version-specific Zenodo DOI [`10.5281/zenodo.24972188`](https://doi.org/10.5281/zenodo.24972188))
- **Zenodo Concept DOI (resolves to all archived versions):** [`10.5281/zenodo.24968102`](https://doi.org/10.5281/zenodo.24968102)
- **Historical Papers I & II Release (`v1.0.0`, untouched):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.0.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.0.0) (commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`, version-specific Zenodo DOI [`10.5281/zenodo.24968103`](https://doi.org/10.5281/zenodo.24968103) — strictly Papers I & II; not assigned to Paper III).

## Publications Included (`v1.1.1`)

### Final Pre-Submission Academic Editions (`v1.1.1`, 12 pt)
- **Paper I (Rev. 4):** *A Superrenormalizable Quantum Gravity--Matter Framework with Nonresonant Purely Virtual Degrees of Freedom* (`paper1/KANON_PAPER1_REV4/`) — 12 pt academic edition with corrected divided-difference and background-covariant Ward identities, `57 pp`, `0` LaTeX warnings/overfull boxes, clean dual-mode arXiv/journal source ZIP.
- **Paper II (Rev. 5):** *Spin(10) Unification in the KANON Quantum Gravity Framework: Radiative Symmetry Breaking and Cosmology* (`paper2/KANON_PAPER2_REV5/`) — 12 pt academic edition with justified effective parameter count and qualified approximate AIC comparison, `13 pp`, `0` LaTeX warnings/overfull boxes, clean dual-mode arXiv/journal source ZIP.
- **Paper III (Rev. 3):** *Charge-Balanced Asymmetric Self-Interacting Dark Matter: Microscopic Realization, Cosmology and Galactic Dynamics* (`paper3/KANON_PAPER3_REV3/`) — 12 pt academic edition with source-exact parent masses, complete 8-Weyl anomaly spectrum ($\nu_R^c$), signed optical-theorem reconciliation, cross-sector nonresonance audit, exact $p=1$ minority fraction, and pure-CDM Table 2 qualification, `20 pp`, `0` LaTeX warnings/overfull boxes, clean dual-mode arXiv/journal source ZIP.
- **Scientific Verification & Editorial Audits (`editorial_v1_1_1_scientific/` & `editorial_v1_1_1/`):** `SCIENTIFIC_REGRESSION_TESTS.json`, `P1_DEPENDENCY_AUDIT.json`, `SOURCE_TO_MANUSCRIPT_CORRESPONDENCE.json`, `FINAL_VERIFICATION_AND_DUAL_RECOMPILE_REPORT.json`, `SHA256SUMS_V1_1_1_SCIENTIFIC.txt`, plus the preserved `editorial_v1_1_1/` editorial supplement and terminology audits.

### Preserved Prior Checkpoints & Historical Baselines (Untouched)
- **Editorial Checkpoint (`434f7df`):** `paper1/KANON_PAPER1_REV3/`, `paper2/KANON_PAPER2_REV4/`, `paper3/KANON_PAPER3_REV2/`.
- **Paper I (Rev. 2), Paper II (Rev. 3), Paper III (Rev. 1):** `paper1/KANON_PAPER1_REV2/`, `paper2/KANON_PAPER2_REV3/`, `paper3/KANON_PAPER3_REV1/` (preserved `v1.1.0` authorized editions).
- **Paper I (Rev. 1), Paper II (Rev. 2):** `paper1/KANON_PAPER1_REV1/`, `paper2/KANON_PAPER2_REV2/` (`v1.0.0` baseline, authenticated in `SHA256SUMS`).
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

## Corrected Paper I and II publication release (v1.1.2)

- [Paper I REV5](paper1/KANON_PAPER1_REV5/)
- [Paper II REV6](paper2/KANON_PAPER2_REV6/)
- [Correction and nonlinear replay evidence](publications/v1.1.2/)

The historical v1.1.1 tag is preserved. Paper III is unchanged in this release. The previous 0.6% scalar-amplitude scale-band diagnostic is not satisfied after the residue correction; see the replay ledger. No new full cosmological likelihood is claimed.
