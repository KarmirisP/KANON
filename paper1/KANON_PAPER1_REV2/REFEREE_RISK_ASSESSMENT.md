# Referee-Risk Assessment (Target: *Classical and Quantum Gravity*) — Final Submission Edition

This assessment evaluates **A Superrenormalizable Quantum Gravity–Matter Framework with Nonresonant Purely Virtual Degrees of Freedom** (`KANON_PAPER1_FINAL.tex`) after completion of the recovered `U34`, `U40`, `U41`, `U42`, `U44G`, `U46G`, `U47`, and `U48` source-level audit.

## Risk Matrix

| Risk ID | Likely Referee Objection | Severity | Current Mitigation in Final Manuscript & Companion | Residual Exposure |
| :--- | :--- | :--- | :--- | :--- |
| **R1** | **"Provenance and scope of pure-gravity curvature-squared coefficients $(-919/120, 977/180, -107/36)$."** | **MEDIUM** *(downgraded from HIGH)* | Standalone `U42` (`8fff9299...`, 39/39 checks), `U44G` (`b0747dda...`, 26/26 checks + 12 65-digit quadratures), and `U46G` (`0bc04afa...`, exact peer match, 16/16 checks + 10 harmonic sums) are recovered, live-executed, and audited across four explicit levels (source authentication, algebraic reproduction, independent $S^2\times S^2$ spectral cross-check, and open general-background proof). Theorem 8 is strictly `CONDITIONAL` and transparently flags that `U46G` adopts `U43`'s common gauge quotient on an Einstein manifold and does not prove arbitrary non-Einstein ($\nabla_\alpha R_{\mu\nu}\neq 0$) Hessians or independent BV measure normalization (**B2**). | **Low–Medium** (fully transparent 4-level boundary; zero overstatement). |
| **R2** | **"Is this just Anselmi's fakeon quantum gravity plus Asorey–López–Shapiro superrenormalizability?"** | **HIGH** | Dedicated Novelty Audit (`Table 6` & `NOVELTY_COMPARISON_TABLE.md`) strictly separates literature dependencies from genuinely new KANON theorems. | **Low–Medium**. |
| **R3** | **"Your gauge beta function $\frac{25}{6}C_A$ differs from Asorey–Falceto–Rachwał (`2012.15693`) $\frac{43}{6}C_A$ at $n=3$."** | **MEDIUM–HIGH** | Closed mathematically in Theorem 9 (`MF-CORR-NR1-01`), recovered `U47` (23/23 checks), and `GAUGE_BETA_RECONCILIATION.md` ($3.56\times 10^{-12}$ Landau-level match). | **Low** (closed). |
| **R4** | **"Is Main Theorem 11 proved or conditional given B1 and Q1–Q3?"** | **MEDIUM** | Main Theorem 11 is explicitly `CONDITIONAL`, cleanly separating external-invariant average continuation (**R1–R4**) from the stronger unintegrated $(E,\vec{k})$-skeleton (**B1**, **Q3**). | **Low**. |
| **R5** | **"Non-Einstein longitudinal rough-Laplacian $\mathring{R}_{\mu\nu}^2$ ambiguity."** | **LOW** *(resolved)* | Resolved in Proposition 10 (`U41` Sec. 3 exact $S^1\times S^3$ compressed Hodge operator $\Pi_T L^2 \Pi_T = t^2 - 4k^2 + 4k^2/t$, 25/25 symbolic + 50-digit quadrature $\implies B_4(Q_3\text{ gauge}) = (-\frac{1}{5}, -\frac{13}{180}, -\frac{1}{8})$). | **Low** (closed at zero gauge background; general non-Einstein pure-gravity BV measure remains in **B2**). |
| **R6** | **"Abelian $U(1)_Y$ Landau pole and curved-space Weyl/$R^2$ running."** | **MEDIUM** | Explicitly separated in Section 12 (`HYP-UV-RG-LANDAU`) as Paper II UV-completion scope. | **Low**. |
| **R7** | **"Numerical verifiers are not proofs."** | **MEDIUM** | Every numerical check is explicitly tagged `[Numerical Benchmark]` and separated from `[Proven]` symbolic theorems. | **Low**. |

## Submission Status
- Author block finalized: `Panagiotis Karmiris`, Independent Researcher, Greece (`unbinder@msn.com`), provisional-author wording removed.
- Unrecovered historical artifacts (`U45S` `7497183c...`, `RC8_RENORMALIZED_REFERENCE_V1`) transparently declared and never substituted by unrelated archives (`RC8_RENORMALIZED_INTERACTING_ACTION_20261203.tar.gz`).
- Ready for external submission upon author review (do not submit externally automatically).
