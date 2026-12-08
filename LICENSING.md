# Licensing and Third-Party Data Governance

**Repository:** `https://github.com/KarmirisP/KANON`  
**Zenodo v1.0.0 Archive:** `https://doi.org/10.5281/zenodo.24968103` (Concept DOI `https://doi.org/10.5281/zenodo.24968102`)  
**Author:** Panagiotis Karmiris (Independent Researcher, Greece)

## 1. Zenodo Archive License Metadata (`v1.0.0`)

The published Zenodo record `24968103` (`v1.0.0`, archived `2026-12-08`) carries the Zenodo metadata license identifier **`cc-by-4.0`** (Creative Commons Attribution 4.0 International) for the deposited release archive (`KarmirisP/KANON-v1.0.0.zip`).

## 2. Repository Code and Manuscript Licensing Note

No standalone root `LICENSE` file was bundled inside the immutable `v1.0.0` Git commit (`27600ea0046b9a39517aa132cb148ce1c7ec4cf0`). Prior to adding a separate permissive software license file (such as MIT or Apache-2.0 for source code alongside CC-BY-4.0 for manuscripts and documentation), the exact code/manuscript dual-licensing choice remains subject to explicit author confirmation. The already published `v1.0.0` Zenodo archive remains governed by its recorded `cc-by-4.0` deposition metadata.

## 3. Third-Party Software and Observational Datasets

- **Third-Party Python/Cosmology Software:** `NumPy`, `SciPy`, `SymPy`, `mpmath`, `PyYAML`, `Matplotlib`, `CLASS`, and `Cobaya` are installed independently by users from their respective upstream distributions under their original open-source licenses and are not vendored in this repository.
- **Third-Party Observational Datasets:** No restricted or third-party cosmological dataset files (`.fits`, `.clik`, `.dat`, `.csv`, `.mrt`, `.hdf5`, `.h5`) from Planck 2018 PR3, BICEP/Keck 2018, DESI DR2, or Pantheon+ are redistributed in this repository or its nested archives (verified programmatically by `reproduce/01_verify_archives_and_manuscripts.py`). Users obtain those datasets directly from their original providers under upstream terms.
