# Data, Code, and Stage A Authority Availability — KANON Paper II (Rev. 2)

All microscopic couplings, spectrum masses, effective-potential derivatives, higher-derivative Wilson coefficients, proton-decay lifetimes, Jordan-frame inflationary observables, seesaw neutrino masses, leptogenesis yields, conditional dark-matter parameters, and live seven-dataset cosmological likelihoods reported in **KANON Paper II (Rev. 2)** (`KANON-ID1-S135-Z2-EQ`) are bound programmatically to the authenticated Stage A source-unified closure archive:

- **Stage A Master Archive:** `KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz`
  - **SHA-256:** `3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892`
  - **Contents:** All five Stage A JSON authority files (`KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json`, `KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json`, `KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json`, `KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json`, `KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json`), source code (`src/p1..p5`), and zero-bypass verification harness (`29/29` checks PASS).
- **Preserved Live Seven-Dataset Cosmology Authority:** `KANON_S135_Z2_EQ_LIVE_7DATASET_COSMOLOGY.json` inside the preserved prior checkpoint:
  - **Prior Same-Action Checkpoint:** `KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz`
  - **SHA-256:** `ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0`
- **Standalone Publication Verifier:** `verify_paper2_rev2.py` independently loads every Stage A JSON authority file, verifies every printed numerical anchor in `KANON_PAPER2_REV2.tex`, checks zero legacy or galactic-scale leakage, checks all 8 limitations (`L1`–`L8`) and verbatim Paper I open theorems, verifies bit-for-bit integrity of all immutable prior manuscripts and manifests, and builds `KANON_PAPER2_REV2_MASTER_BUNDLE.tar.gz` and `KANON_PAPER2_REV2_SHA256SUMS.txt`.
