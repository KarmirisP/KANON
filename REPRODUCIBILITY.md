# Reproducibility Guide — KANON Papers I & II

- **Public GitHub Repository:** `https://github.com/KarmirisP/KANON`
- **Immutable Release (`v1.0.0`):** `https://github.com/KarmirisP/KANON/releases/tag/v1.0.0` (commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`)
- **Zenodo Version-Specific DOI (`v1.0.0`):** `https://doi.org/10.5281/zenodo.24968103` (Concept DOI: `https://doi.org/10.5281/zenodo.24968102`)

This repository contains the frozen, checksum-authenticated `v1.0.0` baseline manuscripts (**Paper I Rev. 1** and **Paper II Rev. 2**), the submission-ready administrative revisions (**Paper I Rev. 2** and **Paper II Rev. 3**, scientifically identical to the `v1.0.0` baselines with updated public Data/Code Availability, IOP-compliant Generative AI disclosures, and verified bibliographies), the recovered standalone foundations authorities, the Stage A source-unified JSON authorities, and a **four-tier portable verification suite** (`reproduce/`) using strictly repository-relative paths.

All 54 original baseline files listed in `SHA256SUMS` are preserved bit-for-bit untouched. The historical `v1.0.0` manifest (`SHA256SUMS_RELEASE.txt`) is preserved unchanged, and the administrative revision artifacts are authenticated in `SHA256SUMS_ADMIN_REV.txt`. See `AI_USE_AND_VALIDATION.md` for full AI-assisted workflow disclosure and verification governance.

---

## 1. Environment & Pinned Dependencies

Tested environment:
- **OS:** Linux (`x86_64`)
- **Python:** `3.12.3`
- **TeX:** `pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian)` + `BibTeX`
- **Core Python packages (`requirements-core.txt`):** `numpy==2.2.6`, `scipy==1.16.2`, `sympy==1.14.0`, `mpmath==1.3.0`, `PyYAML==6.0.2`
- **Cosmology packages (`requirements-cosmology.txt`):** `cobaya==3.5.7`, `classy==3.2.3`, `matplotlib==3.9.1`

### Installation (Tiers 1–3, no external datasets required)
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements-core.txt
```

### Installation (Tier 4, live 7-dataset cosmology)
```bash
pip install -r requirements-cosmology.txt
```

---

## 2. Running the Four Separated Reproduction Tiers

Run Tiers 1–3 plus the Tier 4 environment check in one command:
```bash
PYTHON=.venv/bin/python bash reproduce/run_all.sh
```

Or execute each tier independently:

| Tier | Script | What It Reproduces / Verifies | External Data Needed? | Typical Runtime |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1** | `python reproduce/01_verify_archives_and_manuscripts.py` | Bit-for-bit `SHA256SUMS` (54/54), 8/8 recovered Paper I foundations tarballs, Paper I/II manuscript-to-JSON binding (`17/17` Stage A/cosmology anchors), verbatim open obligations, zero Paper III leakage, recursive security/licensing scan (1,000+ nested items). | No | ~2 s |
| **Tier 2** | `python reproduce/02_recompute_paper1_symbolic.py` | Full standalone Paper I symbolic/analytic companion (`block1`–`block8`: power counting, Vandermonde/Besicovitch, chiral anomalies, distributional `MF-REC-04`, general-$N$ YM beta, curved counterterms, tangent obstruction) + Paper I Rev. 1 symbolic extensions (`Q3*F3` simple zeros, divided-difference Ward identities, full-block `det T = 1` Schur, `phi^n` tower `4+3n`). | No | ~60–90 s |
| **Tier 3** | `python reproduce/03_recompute_paper2_microscopic.py` | Independent Paper II (`KANON-ID1-S135-Z2-EQ`) recomputation from `archived_action.json`: 23/23 roots, `C_0=17377547/200`, `C_1=-29883/40`, `Z_Phi=2`, $W_{10}$ angular positivity & $Z_{F,\min}=43/120$, two-$10_H$ Cauchy interlacing, 50-digit `mpmath` Wilson $\sum Z_j/u_j = 1/h$ (`<1e-13`), PeV Majorana scalaron-decay ODE (`0.118981` vs `0.118985`), AND isolated replay of the embedded Stage A consistency audit (`check_eq.py`, `threshold_bvp.py`, `threshold_inventory.py`). | No | ~25 s |
| **Tier 4** | `python reproduce/04_reproduce_cosmology_likelihood.py --eval-bestfit --packages-path /path/to/cobaya_packages` | Live 7-dataset `CLASS v3.2.3` + `Cobaya v3.5.7` likelihood evaluation at exact 3-generation normal-ordering neutrino masses (verifying $\chi^2_{\mathrm{data}} = 2973.5906$, $\Delta\chi^2 = +2.4623$). | **Yes** (see §4) | ~15–30 s |

---

## 3. Recompiling the Frozen Manuscripts from LaTeX Source

To verify that both frozen PDFs recompile cleanly (outputting into a temporary build directory so the frozen baseline files remain untouched):

```bash
# Paper I (Rev. 1)
mkdir -p /tmp/build_p1 && cp paper1/KANON_PAPER1_REV1/KANON_PAPER1_REV1.tex paper1/KANON_PAPER1_REV1/references.bib /tmp/build_p1/
(cd /tmp/build_p1 && pdflatex -interaction=nonstopmode KANON_PAPER1_REV1.tex && bibtex KANON_PAPER1_REV1 && pdflatex -interaction=nonstopmode KANON_PAPER1_REV1.tex && pdflatex -interaction=nonstopmode KANON_PAPER1_REV1.tex)

# Paper II (Rev. 2)
mkdir -p /tmp/build_p2 && cp paper2/KANON_PAPER2_REV2/KANON_PAPER2_REV2.tex paper2/KANON_PAPER2_REV2/references.bib /tmp/build_p2/
(cd /tmp/build_p2 && pdflatex -interaction=nonstopmode KANON_PAPER2_REV2.tex && bibtex KANON_PAPER2_REV2 && pdflatex -interaction=nonstopmode KANON_PAPER2_REV2.tex && pdflatex -interaction=nonstopmode KANON_PAPER2_REV2.tex)
```

---

## 4. Acquiring External Cosmological Likelihood Datasets (Tier 4)

Restricted or third-party cosmological likelihood datasets are **not redistributed** in this repository. To reproduce Tier 4 live, install the 7 public likelihoods into an external directory using `cobaya-install`:

```bash
export COBAYA_PACKAGES_PATH=/path/to/cobaya_packages
mkdir -p "${COBAYA_PACKAGES_PATH}"
cobaya-install \
  planck_2018_lowl.TT \
  planck_2018_lowl.EE \
  planck_2018_highl_plik.TTTEEE_lite_native \
  planck_2018_lensing.native \
  bicep_keck_2018 \
  bao.desi_dr2 \
  sn.pantheonplus \
  -p "${COBAYA_PACKAGES_PATH}"
```

Then run Tier 4 live evaluation:
```bash
OPENBLAS_NUM_THREADS=1 python reproduce/04_reproduce_cosmology_likelihood.py \
  --eval-bestfit --packages-path "${COBAYA_PACKAGES_PATH}"
```

Upstream dataset references (not redistributed; obtain via original providers or `cobaya-install` under upstream licensing terms):
- **Planck 2018 PR3:** Planck Collaboration, *Astron. Astrophys.* **641**, A6 (2020), `arXiv:1807.06209` (`planck_2018_lowl.TT`, `EE`, `highl_plik.TTTEEE_lite_native`, `lensing.native`).
- **BICEP/Keck 2018 (BK18):** BICEP/Keck Collaboration, *Phys. Rev. Lett.* **127**, 151301 (2021), `arXiv:2110.00483` (`bicep_keck_2018`).
- **DESI DR2 BAO:** DESI Collaboration, *Phys. Rev. D* **112**, 083515 (2025), DOI `10.1103/tr6y-kpc6`, `arXiv:2503.14738` (`bao.desi_dr2`).
- **Pantheon+ SNe Ia:** Brout et al., *Astrophys. J.* **938**, 110 (2022), `arXiv:2202.04077` (`sn.pantheonplus`).

---

## 5. Unavailable Dependencies & Unreproduced Legacy Steps

Every unavailable artifact and every legacy multi-campaign step not re-executed from scratch inside Tiers 1–3 is explicitly documented in [`authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md`](authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md).
