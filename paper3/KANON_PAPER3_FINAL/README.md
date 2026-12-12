# KANON Paper III — numerical reproducibility release

**Charge-Balanced Asymmetric Self-Interacting Dark Matter: Microscopic Realization, Cosmology and Galactic Dynamics** — Panagiotis Karmiris (2026).

The manuscript is the final publication-form paper. Internal revision identifiers and hashes have been moved to the provenance files. Paper IV (R1-conf, CESF-II) is not part of this release. The historically named `cesf_asus_export` fraction-scan files refer to the frozen Paper III EFT; they do not establish validation of Paper IV.

## Verify and reproduce

In the extracted directory, run `sha256sum -c SHA256SUMS.txt` before executing any code. The release includes the sixteen production/adaptation chain files, four configs, original posterior and independent best-fit records, cosmology and galactic evidence, and chain-audit code. To replay in an isolated environment, install NumPy 2.3.5, SciPy 1.17.0, and PyYAML 6.0.3 (the tested Python environment was 3.13.5). Execute `OPENBLAS_NUM_THREADS=1 python -B recompute.py`; this writes `CHAIN_AND_FIT_REPLAY.json`. All four ensembles were independently replayed and passed the convergence gate. This is a statistical replay, not a new likelihood evaluation. `provenance/` preserves the old collection report, original file manifest and frozen reference hashes; the original incomplete flags are intentionally not changed.

The earlier calculations and halo solver are available in the original repository and archive: https://github.com/KarmirisP/KANON/releases/tag/v1.1.0 and https://doi.org/10.5281/zenodo.24972188. The exact historical authority is identified in `provenance/FROZEN_PROVENANCE.json`.

## CLASS and likelihood dependencies

Acquire CLASS v3.2.3 from https://github.com/lesgourg/class_public (use the corresponding upstream release, not current main). Use the archived `DAWN_P3_EVIDENCE/paper3/source/class_v3_2_3_ethos_tensor.patch`; its original paths are machine-specific. In a separate upstream checkout, apply the patch with the two filename headers rewritten to `a/source/perturbations.c` and `b/source/perturbations.c`, and verify the resulting file against `provenance/CLASS_UPSTREAM_SNAPSHOT_HASHES.json`. The original DAWN tree included a local Makefile and generated Cython output; inspect the fingerprints and record any differences. `prepare_class_patch.py` performs the patch and compares the recorded file hashes. It deliberately does not certify a clean build or install anything. The private export collector from the prior review can be used to recover the exact DAWN source if needed. The vendored incomplete upstream tree is not distributed in this package; obtain source and runtime tables under upstream terms. Do not mistake a patch match for full build equivalence.

Use Cobaya 3.5.7 and the likelihood list in `DAWN_P3_EVIDENCE/paper3/authority/LIKELIHOOD_MANIFEST.json`. Obtain Planck, BK18, DESI DR2 and Pantheon+ likelihood packages separately under their original terms (e.g. via `cobaya-install` using the likelihood configuration). The stored YAML and Python files retain the original DAWN paths; adapt paths in a separate copy before running. CLASS/likelihood clean-build replay, matched BK18 multipole-window checks and a fully matched global likelihood comparison are not certified. Preserve the documented prior domains and do not treat conditional AIC arithmetic as unconditional evidence.

## Distribution

The manuscript, author-generated evidence and scripts are intended for public release subject to the author's review of redistribution rights. No restricted third-party likelihood archives or entire vendored CLASS tree are included. Third-party dependencies and catalog material retain their original terms and citations. The author must confirm the appropriate license for their original contribution before depositing. The prior KANON CITATION.cff identifies CC-BY-4.0; this release does not automatically relicense third-party material.

The accompanying publisher stages a new branch/tag; no existing release or main branch is overwritten. The full numerical bundle is committed, not merely attached as a GitHub release asset, so a Zenodo GitHub integration can archive it. A separate manual Zenodo deposition is optional; do not create a duplicate record if the integration is enabled.

## Publish

Confirm distribution and CC-BY-4.0 licensing of the author's contribution (consistent with the prior KANON citation file) and original terms of any third-party components. Enable the existing KANON Zenodo GitHub integration first if a new version of that archive is desired. Then run `bash publish_paper3.sh --confirm-distribution` to stage a draft or add `--publish` to make the GitHub release public. The GitHub archive metadata is supplied in `ZENODO_METADATA_FOR_GITHUB.json`. Use `zenodo_deposit.py` only for a separate, deliberately chosen record, not as a second automatic deposition.
