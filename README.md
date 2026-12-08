# KANON

## Factored Decic Gravity and a Coupled Higher-Derivative Quantum Gravity–Matter Framework

KANON is an exploratory four-dimensional, local, covariant, polynomial higher-derivative quantum gravity–matter research framework employing nonresonant purely virtual (fakeon) extra degrees of freedom, with its tenth-order pure-gravity subsector denoted **Factored Decic Gravity (FDG)**.

## Publications Included (Frozen & Checksum-Authenticated)

- **Paper I (Rev. 1):** Universal benchmark-independent mathematical foundations (`paper1/KANON_PAPER1_REV1/`).
- **Paper II (Rev. 2):** `KANON-ID1-S135-Z2-EQ` conditional matched perturbative $\mathrm{Spin}(10)$ realization and observational cosmology (`paper2/KANON_PAPER2_REV2/`).

> **Epistemic Posture:** `KANON-ID1-S135-Z2-EQ` is presented strictly as a **conditional matched perturbative benchmark**, not an unconditional ultraviolet completion or nonperturbative existence proof. Journal acceptance is not claimed. Experimental Paper III galactic dark-sector studies are excluded from this repository.

## Repository Structure

- `paper1/`: Frozen Paper I (Rev. 1) LaTeX source, PDF, bibliography, proof ledgers, and standalone symbolic companion.
- `paper2/`: Frozen Paper II (Rev. 2) LaTeX source, PDF, bibliography, and Stage A authority binding.
- `authorities/`: Authenticated Stage A source-unified closure, prior S135 checkpoint, live 7-dataset cosmology JSON, and 8 recovered Paper I standalone foundations tarballs (`authorities/historical_authorities/`).
- `releases/`: Original authenticated master `.tar.gz` bundles.
- `reproduce/`: Portable, repository-relative four-tier verification and recomputation suite (zero hardcoded local paths).
- `CLAIM_TO_EVIDENCE_LEDGER.json`: Machine-readable claim-to-evidence mapping (`ESTABLISHED` / `CONDITIONAL` / `OPEN`).
- `REPRODUCIBILITY.md`: Complete installation, LaTeX compilation, Tier 1–4 execution, and third-party cosmological dataset acquisition instructions.
- `SECURITY_AND_LICENSING_AUDIT.md`: Recursive audit of all repository files and nested archives for credentials, private data, and third-party licensing compliance.
- `authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md`: Explicit disclosure of unrecovered historical artifacts (`U45S`, `RC8_RENORMALIZED_REFERENCE_V1`), non-duplicated legacy workspaces, and non-redistributed external cosmology datasets.
- `CITATION.cff`: Machine-readable citation metadata (CFF 1.2.0).

## Quick Verification

Verify all 54 frozen baseline files bit-for-bit:
```bash
sha256sum -c SHA256SUMS
```

Run the portable reproducibility suite (Tiers 1–3 + Tier 4 environment check; see `REPRODUCIBILITY.md` for full setup):
```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements-core.txt
PYTHON=.venv/bin/python bash reproduce/run_all.sh
```

## Open Mathematical Obligations & Limitations

Paper I open/conditional obligations (**B1**, **B2-4**, **Q1**, **Q2**, **Q3**, exhaustive **UVC4** essential BV quotient, and **UVC6**) and Paper II Stage A limitations (**L1**–**L8**) retain their verbatim manuscript classifications in `CLAIM_TO_EVIDENCE_LEDGER.json`.

## Licensing & Visibility

Private pre-release (`git@github.com:KarmirisP/KANON.git`). Public visibility and final licensing remain subject to explicit author approval.
