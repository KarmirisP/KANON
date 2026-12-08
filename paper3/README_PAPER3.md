# KANON Paper III (Rev. 0) — Charge-Balanced Asymmetric SIDM Reproducibility Package (`v1.1.0` Prep)

**Manuscript:** *Charge-Balanced Asymmetric Self-Interacting Dark Matter in the KANON Framework: Microscopic Realization, Cosmology and Galactic Dynamics* (`paper3/manuscript/KANON_PAPER3_REV0.pdf`)  
**Author:** Panagiotis Karmiris  
**Pre-Registered Empirical Disposition:** `CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS`  
**Microscopic Radiative-Stability Verdict (`CB7`):** `PARTIAL_YUKAWA_SECTOR_IMPROVEMENT_WITH_UNRESOLVED_THRESHOLDS`  
**Prior Papers I & II Archive (`v1.0.0`):** `https://doi.org/10.5281/zenodo.24968103` (GitHub tag `v1.0.0`, commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`)  
**Paper III Release DOI (`v1.1.0`):** `https://doi.org/10.5281/zenodo.24972188` (Concept DOI `https://doi.org/10.5281/zenodo.24968102`, GitHub tag `v1.1.0`, commit `0ad7628746da890272554c95ef801eaa80a6c94b`)

---

## 1. Quick Portable Verification (Zero Hardcoded Paths)

```bash
python3 -m venv .venv_paper3
source .venv_paper3/bin/activate
pip install -r paper3/requirements_paper3.txt
python3 paper3/reproduce/verify_paper3_portable.py
```

The portable verifier executes six independent checks in < 10 seconds:
1. **T1:** SHA-256 verification of the locked pre-registration (`PAPER3_PREREGISTRATION.json`, `e1d9fdb99cedb1a5fed33db0d1c37eded7f5158e751625fcd61f807522b18aa4`) and compiled manuscript PDF.
2. **T2:** Dynamic $\mathrm{U}(1)_D \times \mathbb{Z}_{10} \times \mathbb{Z}_2^{\mathrm{ex}}$ anomaly & charge selection recomputation plus `CB7` covariant basis verification.
3. **T3:** Live `CB6D` two-component gravothermal halo integration (`N=112` vs `N=224` resolution convergence `< 1e-3`, $|\Delta E/E| < 10^{-4}$).
4. **T4:** Live native `CLASS v3.2.3` ETHOS mixed-DM ($\Omega_{\mathrm{cdm}}h^2 = 0.024$, $\Omega_{\mathrm{idm}}h^2 = 0.096$, $a_{\mathrm{idm\text{-}dr}} = 8.8949\times 10^{-6}\,\mathrm{Mpc}^{-1}$, $n=4$) recomputation of $\sigma_8$ and $N_{\mathrm{eff}}$ (falls back cleanly to JSON audit if `classy` is absent).
5. **T5:** Programmatic verification of the locked Phase 5 pre-registered verdict and failure-rate audit (`max_failure_rate = 4.5% <= 10%`).
6. **T6:** Direct token-level verification of `KANON_PAPER3_REV0.tex` against the JSON authorities.

---

## 2. Third-Party Observational Dataset Acquisition (Not Redistributed)

Restricted third-party cosmological likelihoods and external archival catalogs are **not redistributed** here. To rerun the full Phase 3 & Phase 4 pipelines from raw sources:

- **SPARC (Class 1 Historical):** Lelli, McGaugh & Schombert (2016), *AJ* 152, 157 (`http://astroweb.cwru.edu/SPARC/`).
- **LITTLE THINGS (Class 2 External, 17 disjoint dwarfs):** Oh et al. (2015), *AJ* 149, 180 — VizieR catalog `J/AJ/149/180` (`rotdmbar`, `rotdm`, `table1`).
- **GHASP Massive Spirals (Class 2 External, 44 disjoint spirals):** Epinat et al. (2008), *MNRAS* 388, 500 (VizieR `J/MNRAS/388/500`) + Korsaga et al. (2019), *MNRAS* 482, 154 (VizieR `J/MNRAS/482/154`).
- **Milky Way dSphs (4 Class 1 K17 + 8 Class 2 External):** McConnachie (2012), *AJ* 144, 4 (VizieR `J/AJ/144/4`) + Battaglia et al. (2022), *A&A* 657, A54 (VizieR `J/A+A/657/A54`, Gaia eDR3 orbits).
- **Clusters & Galaxy Groups (5 disjoint Class 2 + 2 Class 1; 10 disjoint Class 2):** Newman et al. (2013), *ApJ* 765, 25 (arXiv:1209.1392) and Newman et al. (2015), *ApJ* 814, 26 (arXiv:1503.05282).
- **Cosmological Likelihoods (CLASS v3.2.3 + Cobaya 3.5.7):**
  ```bash
  cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE \
    planck_2018_highl_plik.TTTEEE_lite_native planck_2018_lensing.native \
    bicep_keck_2018 bao.desi_dr2 sn.pantheonplus -p /path/to/cobaya_pkgs
  ```

---

## 3. Release-Readiness Checklist (`v1.1.0` — Local Preparation Only)

- [x] Papers I & II (`main`, `v1.0.0`, Zenodo `10.5281/zenodo.24968103`) preserved 100% unmodified.
- [x] Isolated branch `paper3-v1.1.0-prep` created locally (NOT pushed to remote; Zenodo NOT triggered).
- [x] Pre-registration locked prior to Class 2 evaluation (`SHA-256: e1d9fdb9...`).
- [x] Clean-environment portable replay (`verify_paper3_portable.py`) verified 6/6 PASS.
- [x] Zero restricted third-party data, secrets, or machine-specific paths in `paper3/reproduce/`.
- [ ] Author final sign-off on Paper III Rev. 0 text, AI/COI/funding declarations, and decision to merge & tag `v1.1.0`.
