# KANON

## Factored Decic Gravity and a Coupled Higher-Derivative Quantum Gravity–Matter Framework

KANON is an exploratory four-dimensional, local, covariant, polynomial higher-derivative quantum gravity–matter research framework employing nonresonant purely virtual (fakeon) extra degrees of freedom, with its tenth-order pure-gravity subsector denoted **Factored Decic Gravity (FDG)**.

- **Public Repository:** [`https://github.com/KarmirisP/KANON`](https://github.com/KarmirisP/KANON)
- **Immutable Reproducibility Release (`v1.0.0`):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.0.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.0.0) (commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`)
- **Zenodo Version-Specific DOI (`v1.0.0`):** [`10.5281/zenodo.24968103`](https://doi.org/10.5281/zenodo.24968103)
- **Zenodo Concept DOI (all versions):** [`10.5281/zenodo.24968102`](https://doi.org/10.5281/zenodo.24968102)

## Publications Included

### Submission-Ready Administrative Revisions (Preserving All Scientific Content Identically)
- **Paper I (Rev. 2):** Universal benchmark-independent mathematical foundations (`paper1/KANON_PAPER1_REV2/`) — adds public GitHub/Zenodo availability, IOP-compliant Generative AI disclosure, AI-assisted methodology documentation, and verified bibliography repairs with zero scientific-content changes vs. Rev. 1.
- **Paper II (Rev. 3):** `KANON-ID1-S135-Z2-EQ` conditional matched perturbative $\mathrm{Spin}(10)$ realization and observational cosmology (`paper2/KANON_PAPER2_REV3/`) — adds dedicated Data and Code Availability, IOP-compliant Generative AI disclosure, AI-assisted methodology documentation, and verified bibliography repairs with zero scientific-content changes vs. Rev. 2.

### Frozen `v1.0.0` Baseline Manuscripts (Preserved Bit-for-Bit Untouched)
- **Paper I (Rev. 1):** `paper1/KANON_PAPER1_REV1/` (authenticated in `SHA256SUMS`).
- **Paper II (Rev. 2):** `paper2/KANON_PAPER2_REV2/` (authenticated in `SHA256SUMS`).

> **Epistemic Posture:** `KANON-ID1-S135-Z2-EQ` is presented strictly as a **conditional matched perturbative benchmark**, not an unconditional ultraviolet completion or nonperturbative existence proof. Journal acceptance is not claimed. Experimental Paper III galactic dark-sector studies are excluded from this repository.

## Repository Structure

- `paper1/`: Frozen Paper I (Rev. 1) baseline and submission-ready administrative revision Paper I (Rev. 2).
- `paper2/`: Frozen Paper II (Rev. 2) baseline and submission-ready administrative revision Paper II (Rev. 3).
- `authorities/`: Authenticated Stage A source-unified closure, prior S135 checkpoint, live 7-dataset cosmology JSON, and 8 recovered Paper I standalone foundations tarballs (`authorities/historical_authorities/`).
- `releases/`: Original authenticated master `.tar.gz` bundles (preserved bit-for-bit untouched).
- `reproduce/`: Portable, repository-relative four-tier verification and recomputation suite (zero hardcoded local paths).
- `CLAIM_TO_EVIDENCE_LEDGER.json`: Machine-readable claim-to-evidence mapping (`ESTABLISHED` / `CONDITIONAL` / `OPEN`).
- `REPRODUCIBILITY.md`: Complete installation, LaTeX compilation, Tier 1–4 execution, and third-party cosmological dataset acquisition instructions.
- `DATA_CODE_AVAILABILITY.md`: Formal Paper I & II Data and Code Availability statements and Zenodo/GitHub archive identifiers.
- `AI_USE_AND_VALIDATION.md`: Generative AI use disclosure, workflow documentation, and four-layer verification governance aligned with IOP Publishing policy.
- `LICENSING.md` & `SECURITY_AND_LICENSING_AUDIT.md`: Licensing metadata (`cc-by-4.0` on Zenodo `v1.0.0`), dataset redistribution compliance, and recursive security audit.
- `authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md`: Explicit disclosure of unrecovered historical artifacts (`U45S`, `RC8_RENORMALIZED_REFERENCE_V1`), non-duplicated legacy workspaces, and non-redistributed external cosmology datasets.
- `CITATION.cff`: Reconciled machine-readable citation metadata (CFF 1.2.0, `version: 1.0.0`, version DOI `10.5281/zenodo.24968103`, concept DOI `10.5281/zenodo.24968102`). *(Note: the immutable `v1.0.0` tag and Zenodo zip contained `version: 0.2.0-pre`; reconciled here on `main` without altering `v1.0.0`.)*
- `SHA256SUMS`, `SHA256SUMS_RELEASE.txt`, `SHA256SUMS_ADMIN_REV.txt`: Preserved baseline and `v1.0.0` manifests plus the administrative revision manifest.

## Quick Verification

Verify all 54 frozen baseline files bit-for-bit:
```bash
sha256sum -c SHA256SUMS
```

Verify the administrative revision files and manuscripts:
```bash
sha256sum -c SHA256SUMS_ADMIN_REV.txt
```

Run the portable reproducibility suite (Tiers 1–3 + Tier 4 environment check; see `REPRODUCIBILITY.md` for full setup):
```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements-core.txt
PYTHON=.venv/bin/python bash reproduce/run_all.sh
```

## Open Mathematical Obligations & Limitations

Paper I open/conditional obligations (**B1**, **B2-4**, **Q1**, **Q2**, **Q3**, exhaustive **UVC4** essential BV quotient, and **UVC6**) and Paper II Stage A limitations (**L1**–**L8**) retain their verbatim manuscript classifications in `CLAIM_TO_EVIDENCE_LEDGER.json`.
