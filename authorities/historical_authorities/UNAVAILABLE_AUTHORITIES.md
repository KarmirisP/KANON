# Unavailable or Non-Redistributed Authorities & Unreproduced Steps

In strict adherence to reproducible-research governance, this document lists every historical artifact or external dataset that is **not** included in this repository, its provenance status, and how any downstream claim is affected.

## 1. Unrecovered Historical Paper I Standalone Tarballs (2 Artifacts)
Per `paper1/KANON_PAPER1_REV1/SOURCE_AUTHORITY_MANIFEST.json`, 8 of 10 historical Paper I standalone foundations tarballs (`KANON_U34`, `U40`, `U41`, `U42`, `U44G`, `U46G`, `U47`, `U48`) are recovered, SHA-256 authenticated, and included in `authorities/historical_authorities/paper1_foundations/`. Two historical artifacts remain unrecovered:

1. **`U45S`** (recorded peer SHA-256 `7497183c8cdb477298ac762b889e0835229da0f4a554bae3adbad9ea1591b73a`):
   - *Status:* Not recovered on local or cloud archives.
   - *Impact & Mitigation:* Its mathematical content (prefix-cone vector $m=3\dots 6$, distributional identity $\varepsilon [x/(x^2+\varepsilon^2)]^2 \to (\pi/2)\delta(x)$, and 31-digit benchmark) is independently re-derived from scratch in `paper1/KANON_PAPER1_REV1/companion/verify_kanon_foundations_all.py` (Block 4, `MF-REC-04`) and executed in Tier 2 (`reproduce/02_recompute_paper1_symbolic.py`). It is explicitly distinguished from historical `U45S`.
2. **`RC8_RENORMALIZED_REFERENCE_V1`** (recorded peer SHA-256: none):
   - *Status:* Not recovered on local or cloud archives.
   - *Impact & Mitigation:* Strictly not substituted by older bare `RC8` seeds. Paper I (Rev. 1) is formulated around the universal benchmark-independent architecture $S_{\mathrm{KANON}}[\theta_{\mathrm{UV}}, \theta_{\mathrm{IR}}]$, so no Paper I theorem depends on `RC8_RENORMALIZED_REFERENCE_V1`.

## 2. Historical Intermediate Multi-Campaign Workspaces (Paper II Stage A Legacy Chain)
The original development scripts inside `authorities/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/src/u1..u5` and `authorities/KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR/src/s1..s5b` were preserved bit-for-bit untouched in `SHA256SUMS` as historical audit provenance. Those legacy scripts import intermediate workspaces from earlier development checkpoints (`KANON_V4R_NATIVE_RECONCILIATION_AND_SCALE_REPAIR`, `KANON_NATIVE_COUPLED_FLOW_AND_VACUUM`, `KANON_FINAL_COMMON_ACTION_AND_PAPER2`, `KANON_DAWN_DECISIVE_COMPLETION`, `KANON_H3B_UVC_CONSOLIDATED_CLOSURE`, `KANON_V4R_NATIVE_CLOSURE`), which are **not** duplicated in full in this lightweight public release.
- *Mitigation:* Tier 3 (`reproduce/03_recompute_paper2_microscopic.py`) independently recomputes the core Paper II microscopic identities from `archived_action.json` and replays the embedded independent Stage A consistency audit (`KANON_S135_EQ_SOURCE_CONSISTENCY_AUDIT.zip`: `check_eq.py`, `threshold_bvp.py`, `threshold_inventory.py`) in an isolated temporary directory. Full multi-loop numerical recomputation of the intermediate `V4R` / `H3B` figure-eight and noncommuting Class A integrands from scratch without the legacy workspace chain is NOT re-executed inside Tier 3 and is explicitly recorded as **verified via authenticated Stage A JSON + embedded consistency audit replay**.

## 3. External Third-Party Cosmological Likelihood Datasets (Tier 4)
Restricted or third-party cosmological likelihood datasets (**Planck 2018 PR3**, **BICEP/Keck 2018**, **DESI DR2 BAO**, **Pantheon+**) are **not redistributed** in this repository to respect upstream data licenses and repository size limits.
- *Mitigation:* `REPRODUCIBILITY.md` provides exact `cobaya-install` commands to acquire all 7 datasets directly from their official upstream repositories, after which `reproduce/04_reproduce_cosmology_likelihood.py --eval-bestfit --packages-path <PATH>` reproduces the live 7-dataset likelihood evaluation ($\chi^2_{\mathrm{data}} = 2973.5906$).

## 4. Excluded Experimental Research
Experimental Paper III galactic dark-sector studies (including `SIDM30-G`, `K14B`, `K15–K17`, and `KANON-CB80`) are intentionally excluded from this Papers I & II reproducibility release.
