# KANON Technical Reproducibility and Provenance Supplement (`v1.1.1` Editorial Companion)

This supplement preserves every internal research-program identifier, historical checkpoint progression, cryptographic SHA-256 manifest, verification check count, implementation bug-correction history, and unrecovered historical artifact record relocated out of the main text of **KANON Paper I (Rev. 3)**, **KANON Paper II (Rev. 4)**, and **KANON Paper III (Rev. 2)** for standard academic readability.

> **Important Epistemic Note:** Relocating internal identifiers, archive records, and development histories into this supplement **does not resolve** any underlying mathematical obligation, radiative-stability obstruction, cosmological caveat, or empirical limitation. Every scientific limitation remains stated in full in the revised manuscripts and archived in the immutable Zenodo releases (`v1.0.0`: `https://doi.org/10.5281/zenodo.24968103`; `v1.1.0`: `https://doi.org/10.5281/zenodo.24972188`; concept DOI: `https://doi.org/10.5281/zenodo.24968102`).

---

## 1. Public Archive & Master Bundle Integrity Registry

- **Public GitHub Repository:** `https://github.com/KarmirisP/KANON`
- **Zenodo Concept DOI (all versions):** `https://doi.org/10.5281/zenodo.24968102`
- **Immutable Release `v1.0.0` (Papers I & II):** commit `27600ea0046b9a39517aa132cb148ce1c7ec4cf0`, Zenodo DOI `https://doi.org/10.5281/zenodo.24968103` (`KarmirisP/KANON-v1.0.0.zip`, `6,760,862` bytes, `md5:8514c8b08ebfb9a6c756c0b0f2304338`)
- **Immutable Release `v1.1.0` (Papers I–III):** commit `0ad7628746da890272554c95ef801eaa80a6c94b`, Zenodo DOI `https://doi.org/10.5281/zenodo.24972188` (`KarmirisP/KANON-v1.1.0.zip`, `10,651,980` bytes, `md5:681b0196008d8cdd16f1df01860e3645`)
- **Pre-Editorial Authenticated Authorized Masters (Preserved Untouched):**
  - Paper I (`KANON_PAPER1_REV2_FINAL_AUTHORIZED_BUNDLE.tar.gz`): `66d8b9a4d181a1445ab2a936c20a94e9c861ee2e2a37dfb7862117b51f709eb3`
  - Paper II (`KANON_PAPER2_REV3_FINAL_AUTHORIZED_BUNDLE.tar.gz`): `5e7f6440deb0aff765661e4a7ad56677dddc83319ef929c9f8f827ca3a113621`
  - Paper III (`KANON_PAPER3_REV1_FINAL_AUTHORIZED_BUNDLE.tar.gz`): `ea87cd43889874d5f0dbf170bea6c773e5b2067926127335733c61c1e644840c`

---

## 2. Paper I — Historical Foundations Archive Provenance (Relocated from Rev. 2 Appendix)

The following internal research archives and standalone foundations packages correspond to the derivations in Paper I (Rev. 3). Eight recovered standalone tarballs (`U34`, `U40`, `U41`, `U42`, `U44G`, `U46G`, `U47`, `U48`) are publicly redistributed in `authorities/historical_authorities/paper1_foundations/` (208/208 automated checks passing when executed). Two historical peer packages remain **unrecovered** and are never substituted:

| Internal Authority ID | SHA-256 Prefix / Status | Origin | Public Paper I (Rev. 3) Role |
|---|---|---|---|
| `KANON_U33D` | `4b567630...695a` (PASS) | Historical archive | Universal platform, Admissibility Conditions (A1)–(A5), Vieta $N-1$, reference spectrum $\mathcal{B}_{\mathrm{ref}}$, $J_{5\times 5}$ |
| `GATE01_CONSOLIDATED` | `3b3a9139...2a92` (PASS) | Historical archive | Conditional consistency theorem, kinematic exclusion, Hilbert counterexample, Hypotheses H1 & H2 |
| `GATE01_ADDENDUM` | `6ac55a8c...6b18` (PASS) | Historical archive | Resonant dyadic example ($M_2 = 2M_1$) three-prescription obstruction, Hypotheses H3–H5 |
| `KANON_U48A` / `U45A` | `1e264207...` / `2660d2f2...` (PASS) | Historical archive | Chiral BV closure, $Q_2$ endomorphism, two-loop cut-local Slavnov–Taylor |
| `KANON_NR1` | `1d772f8d...8518` (PASS) | Historical archive | Nonresonant BV transfer, $\gamma$–$Z$ mixing (commuting determinant $37/6\,C_A$ superseded by noncommuting $25/6\,C_A$) |
| `KANON_GATE03A` / `BARYO` | `d98031d0...` / `b1c0f892...` (PASS) | Historical archive | Landau-level $25/6\,C_A$ & $(C_0, C_1)$ cross-checks |
| `U34`, `U40`, `U41` | `e347f134...`, `c2f78cb2...`, `76694b62...` | Public `v1.0.0` | Tree universality, scalaron/matter $(C_0,C_1)$, $S^1\times S^3$ $\Pi_T L^2\Pi_T$ $\mathring{R}_{\mu\nu}^2$ resolution |
| `U42`, `U44G`, `U46G` | `8fff9299...`, `b0747dda...`, `0bc04afa...` | Public `v1.0.0` | Ricci-flat, $S^1\times S^3$, $S^2\times S^2$ pure-gravity determinants (Hypothesis H2 remains open for general non-Einstein BV) |
| `U47`, `U48` | `8c5b8a47...`, `fd77c61c...` | Public `v1.0.0` | Native YM $25/6\,C_A$, Higgs $W=4$ residue, rank-5 tangent obstruction & 23-operator span |
| `RC8_MINIMAL_EXPB_Q2MAJ_V1` | `45f1f362...9e61` (PASS) | Frozen bare seed | Resonant dyadic counterexample ($M_2 = 2M_1$) & heat-kernel arithmetic benchmark |
| `MF-REC-01`–`05`, `MF-CORR-NR1-01` | Independent derivations | Paper I §§5–9 | Self-contained derivations cross-checked against `U34`–`U48`; `MF-REC-04` independently re-derives unrecovered `U45S` |
| `U45S` (`7497183c...`) & `RC8_RENORMALIZED_REFERENCE_V1` | **NOT RECOVERED** | External historical | Explicitly unrecovered; Dec-3 `RC8_RENORMALIZED_INTERACTING_ACTION_20261203.tar.gz` (`91baf6d2...`) is never substituted |

### Residual Obligation Crosswalk (Internal ID $\leftrightarrow$ Public Name)
- `B1` $\leftrightarrow$ **Hypothesis H1** (Multi-vertex collinear pinch regularity at $L\ge 3$; status: *open*)
- `B2-4` $\leftrightarrow$ **Hypothesis H2** (General curved-background BV measure and horizontal metric-tensor Wodzicki symbol; status: *conditional/open*)
- `Q1` $\leftrightarrow$ **Hypothesis H3** (All-order $L\ge 3$ Lowenstein BPHZL massless infrared subtraction and $-X_1$ compatibility; status: *conditional/open*)
- `Q2` $\leftrightarrow$ **Hypothesis H4** (Curved-background special-gauge functional transfer; status: *open*)
- `Q3` $\leftrightarrow$ **Hypothesis H5** (Uniform large-$|k|$ decay for collinear-infinity wavefront pushforward; status: *open*)
- `UVC4` $\leftrightarrow$ **Open Problem O1** (Exhaustive essential BV cohomology quotient; status: *open*)
- `UVC6` $\leftrightarrow$ **Open Problem O2** (Nonperturbative continuum completion and unprojected Osterwalder–Schrader reflection positivity; status: *open*)

---

## 3. Paper II — Historical Benchmark Progression & Stage A Authority (Relocated from Rev. 3 Appendix)

The reference $\mathrm{Spin}(10)$ realization in Paper II (Rev. 4) corresponds to internal benchmark **`KANON-ID1-S135-Z2-EQ`**, bound to the Stage A source-unified archive `KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz` (SHA-256 `3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892`, preserving prior checkpoint `ef98aa23fb0d...`). Earlier superseded checkpoints retained read-only in the historical archive:

| Internal Checkpoint | $M_*$ [GeV] | $45_H$ Roots | $g_U(M_*)$ | Live $\chi^2$ | Superseded Structural Issue |
|---|---|---|---|---|---|
| `V3` | $6.50\times 10^{16}$ | $(2.3, 11.3)$ | $0.4965$ | $2974.66$ | Retired: $b=0.90$ classical tree triplet tachyon; legacy $Q_3^2$ cut typo |
| `V4` | $6.50\times 10^{16}$ | $(18.4, 90.4)$ | $0.4965$ | $2973.72$ | Retired: bare-tree $H_{\mathrm{rad}}$ collision at $\mu = 0.92 M_*$; non-native vertices |
| `V4R` | $6.50\times 10^{16}$ | $(18.4, 90.4)$ | $0.4965$ | $2973.62$ | Retired: $Z_\Phi=1$ vs. $2$ normalization mismatch |
| `S135-Z2` | $4.81\times 10^{16}$ | $(6.1, 13.9)$ | $0.5033$ | $2973.55$ | Superseded: unbalanced $b_1 = 0.06593$ gave $H_{\mathrm{trip}} < 0$; RG loop unclosed |
| `S135-Z2-EQ` (Paper II Rev. 4) | $4.81\times 10^{16}$ | $(6.1, 13.9)$ | $0.5006$ | $2973.59$ | Reference realization: single $V_{\mathrm{eff}}$, $Z_\Phi=2$, reconciled 2-loop betas, consistent Wilson $\tau_p$, limitations `L1`–`L8` |

---

## 4. Paper III — Development Provenance, Bug-Correction History & Pre-Registration Log

### Internal Stage & Archive Mapping
- **`CB6` master archive** (`KANON_PAPER3_CB6_CLOSURE_MASTER_BUNDLE.tar.gz`, SHA-256 `3692c743e940456f787d4a30de2b28f1f8c649cb59ebf8297a7b49f3581b1c03`): `19/19` computed gate checks (`CB6A` 5, `CB6B` 5, `CB6C` 4, `CB6D` 5) + `7/7` upstream integrity + `5/5` cross-gate invariants (`31/31 PASS`).
- **`CB7` radiative-stability audit** (`paper3/results/CB7_MINIMAL_RADIATIVE_STABILITY_REPAIR.json`, `5/5 PASS`):
  - **Recorded bug corrections (excluded from main-text scientific findings, preserved here for audit traceability):** (i) The archived `CB6C` radiative-loop diagnostic used prefactor $-L^2/(4\pi^2)$ instead of the native left-Weyl amplitude $-L^2/(8\pi^2)$, overcounting the absorptive self-energy width by exactly `2.0x` relative to $\Gamma(\Sigma_i \to \psi_+\psi_-)$ and $\Gamma(\Sigma_i \to \nu_L\nu_L)$ (`T_Sigma = 27056.95` archived vs. `13528.48` reconciled; phase-only lower bound `7002.86` archived vs. `3501.43` reconciled); (ii) `CB6C` used a non-covariant conjugate outer product $\lambda^*\lambda^T$ (basis-transform error `0.3596`) instead of the covariant Hermitian matrix $H = \lambda\lambda^\dagger + \frac{1}{2}\eta\eta^\dagger$ (basis-transform residual `5.57e-20`, CP trace residual `3.55e-15`). Correcting both bugs leaves `CB6A` decay widths, `CB6B` continuous reheating, and `CB6D` halo profiles completely unchanged.
  - **Machine-readable `CB7` verdict:** `PARTIAL_YUKAWA_SECTOR_IMPROVEMENT_WITH_UNRESOLVED_THRESHOLDS`.
- **Pre-registration protocol lock & modification chronology:**
  - Protocol file: `paper3/preregistration/PAPER3_PREREGISTRATION.json`, SHA-256 `e1d9fdb99cedb1a5fed33db0d1c37eded7f5158e751625fcd61f807522b18aa4` (locked `2026-12-08T09:20:53Z`).
  - **Chronology qualification:** An initial Phase 2 lock was created prior to external evaluation, then re-locked **once** after an initial execution crashed with `ZeroDivisionError` due to three raw VizieR parsing/unit defects (LITTLE THINGS dimensionless $R/R_{0.3}$ and $V/V_{0.3}$ columns; GHASP duplicate approaching/receding radial rows; Korsaga et al. 2019 $10^8\,L_\odot$ luminosity units). No microphysical parameters, branch fractions, priors, or acceptance thresholds were altered during this data-parsing repair. Because the external catalogs are publicly published archival datasets and the parser repair occurred after an initial aborted run, Paper III (Rev. 2) explicitly qualifies the protocol as a *locked evaluation protocol* rather than claiming strict independent blinding.
- **Machine-readable Phase 5 empirical verdict (`paper3/results/P5_FINAL_EMPIRICAL_VERDICT.json`):** `CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS` (`8/13` internal decision predicates passed; `max_failure_rate = 4.5%` on GHASP circular-orbit, `9.1%` on GHASP Gnedin-type).
- **Historical galactic development stages:** `K14B` (retired static-isothermal Jeans failure on dense galaxies), `K15`–`K17` (dynamical gravothermal SPARC/dSph/cluster calibration runs).

---

## 5. Independent Recomputation vs. Historical Outputs

- **Independently recomputed from scratch in portable `v1.1.0` scripts (`reproduce/01`–`04` & `paper3/reproduce/verify_paper3_portable.py`):** Paper I symbolic Blocks 1–8 and Rev. 1 extensions; Paper II 23-root spectrum, $(C_0, C_1)$, $W_{10}$ positivity, two-$10_H$ Cauchy interlacing, 50-digit Wilson matching, PeV DM ODE, embedded Stage A audit replay, and live 7-dataset Cobaya likelihood; Paper III $\mathbb{Z}_{10}$ anomalies, `CB7` covariant basis & optical check, live `CB6D` halo $N=112/224$ convergence, live native `CLASS v3.2.3` ETHOS spot check, and Phase 5 programmatic verdict.
- **Authenticated historical / full-campaign JSON outputs (not re-run inside quick portable verifiers due to runtime or external dataset size):** Full 131-galaxy SPARC Protocols A & B (`~37 min`), full external LITTLE THINGS + GHASP + dSph + cluster/group suite (`~12 min`), live 7-dataset Cobaya refits (`~14 min`, requiring external `cobaya-install` datasets), and historical Paper I curved-space archive logs (`U40`–`U48`).
- **Unavailable historical artifacts:** `U45S` (`7497183c...`, independently re-derived in Paper I) and `RC8_RENORMALIZED_REFERENCE_V1` (not substituted).
