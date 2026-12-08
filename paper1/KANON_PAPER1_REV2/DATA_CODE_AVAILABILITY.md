# Data and Code Availability — KANON Papers I & II

## Public Repository and Permanent Archive

- **Public GitHub Repository:** [`https://github.com/KarmirisP/KANON`](https://github.com/KarmirisP/KANON)
- **Immutable Reproducibility Release (`v1.0.0`):** [`https://github.com/KarmirisP/KANON/releases/tag/v1.0.0`](https://github.com/KarmirisP/KANON/releases/tag/v1.0.0) (Git commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`)
- **Zenodo Version-Specific DOI (`v1.0.0`):** [`10.5281/zenodo.24968103`](https://doi.org/10.5281/zenodo.24968103) (record `24968103`, published `2026-12-08`, archive `KarmirisP/KANON-v1.0.0.zip`, `6,760,862` bytes, `md5:8514c8b08ebfb9a6c756c0b0f2304338`)
- **Zenodo Concept DOI (all versions):** [`10.5281/zenodo.24968102`](https://doi.org/10.5281/zenodo.24968102) *(Distinct from the version-specific DOI; manuscripts cite the immutable `v1.0.0` version DOI `10.5281/zenodo.24968103`.)*

---

## Paper I (Rev. 2) — Universal Mathematical Foundations

No new experimental or observational data were collected in this theoretical study. The computational companions, symbolic verification programs, numerical verification results, supporting mathematical authorities, and machine-readable proof-dependency ledgers are publicly available through the KANON research repository (`https://github.com/KarmirisP/KANON`).

The version-specific reproducibility release (`v1.0.0`) is archived on Zenodo at `https://doi.org/10.5281/zenodo.24968103`.

The archive includes software dependency specifications (`requirements-core.txt`), reproducibility instructions (`REPRODUCIBILITY.md`), cryptographic integrity manifests (`SHA256SUMS`, `SHA256SUMS_RELEASE.txt`, `SHA256SUMS_ADMIN_REV.txt`), and an explicit classification of established results, conditional conclusions, and outstanding mathematical obligations (`CLAIM_TO_EVIDENCE_LEDGER.json`). The scope of the independently reproduced calculations and the limitations arising from unavailable historical artifacts are documented in `REPRODUCIBILITY.md` and `authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md`.

---

## Paper II (Rev. 3) — `KANON-ID1-S135-Z2-EQ` Realization and Cosmology

The computational implementation, microscopic benchmark parameters, numerical results, symbolic and numerical verification programs, and supporting scientific authorities for the `KANON-ID1-S135-Z2-EQ` realization are publicly available through the KANON research repository (`https://github.com/KarmirisP/KANON`).

The version-specific reproducibility release (`v1.0.0`) is permanently archived on Zenodo at `https://doi.org/10.5281/zenodo.24968103`.

The cosmological analysis uses previously published observational data from:
- **Planck 2018 PR3** (Planck Collaboration, *Astron. Astrophys.* **641**, A6 (2020), `arXiv:1807.06209`)
- **BICEP/Keck 2018 (BK18)** (BICEP/Keck Collaboration, *Phys. Rev. Lett.* **127**, 151301 (2021), `arXiv:2110.00483`)
- **DESI DR2 BAO** (DESI Collaboration, *Phys. Rev. D* **112**, 083515 (2025), DOI `10.1103/tr6y-kpc6`, `arXiv:2503.14738`)
- **Pantheon+ SNe Ia** (Brout et al., *Astrophys. J.* **938**, 110 (2022), `arXiv:2202.04077`)

These external observational datasets are **not redistributed** in this repository. They are available from their respective original providers and via `cobaya-install` (see `REPRODUCIBILITY.md` §4), and remain subject to their original access and licensing conditions.

The reproducibility archive provides benchmark inputs, numerical outputs, software dependency specifications (`requirements-core.txt`, `requirements-cosmology.txt`), integrity manifests, and instructions for configuring `CLASS` (`v3.2.3`) and `Cobaya` (`v3.5.7`). It explicitly distinguishes authenticated historical results from independently recomputed calculations and documents outstanding reproducibility limitations.
