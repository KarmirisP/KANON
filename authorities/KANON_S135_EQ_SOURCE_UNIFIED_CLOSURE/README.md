# DAWN — KANON S135-Z2-EQ Source-Unified Spectrum & Functional Closure

## Disposition

**`CONDITIONAL_MATCHED_PERTURBATIVE_BENCHMARK_S135_Z2_EQ__SOURCE_UNIFIED_WITH_EXPLICIT_LIMITATION_LEDGER__NOT_UNCONDITIONAL_ACCEPTANCE`**

This campaign consumes `KANON_S135_EQ_SOURCE_CONSISTENCY_AUDIT.zip` (`SHA-256: fcabd9ffd74923d4b524ed773fefbb1d4f6bb6723aa5b3f0393c2c8bc7b14a6d`, `13/13` `SHA256SUMS` OK, `run.sh` replayed cleanly) while preserving the prior accepted checkpoint `KANON_S135_SAME_ACTION_ACCEPTANCE_REPAIR_MASTER_BUNDLE.tar.gz` (`SHA-256: ef98aa23fb0d757e7084c879d626311094f4088bb4e38aecef8cab1faef9acc0`), Paper I, Paper II, Paper II Rev 1, and all 10 historical/audit archives bit-for-bit untouched.

---

## Summary of Resolutions Across All 5 Priorities

| Priority | Resolution Implemented | Key Verified Numbers |
|---|---|---|
| **1. Common scalar spectrum (`u1`)** | Derived the full two-$10_H$ Dimopoulos–Wilczek mass matrix and proved the exact Cauchy-interlacing bound ($\mathrm{Tr}\,\mathcal{M}_T^2 = (\kappa_1+\kappa_2)v^2$ independent of $M_{DT}$; $\det\mathcal{M}_T^2 \le \kappa_1\kappa_2 v^4$). Fixed swapped `16H_q`/`16H_l` $B-L$ weights. | Portal-only $M_T = 9.3254\times 10^{15}$ GeV ($h=0.03693$) leaves `0.225%` (`2.30e-3` w/ $16_H$) 1-loop spread; $M_T = 2.3955\times 10^{16}$ GeV ($\Delta h_T = +0.18566$) is logged explicitly as a BVP threshold parameter (NOT a derived microscopic prediction at frozen $\kappa_{45,10}=0.0075$). |
| **2. Common beta normalization (`u1`, `u2`)** | Added exact Machacek–Vaughn 2-loop Yukawa contributions to $-1477/6$, reconciled portal betas directly from the actual $10_H/16_H$ mass operators, added $\kappa_{10},\kappa_{16}$ running, and separated 2-deriv EFT $[\mu_G, M_*]$ from native HD UV running ($b_{10,\mathrm{UV}}=+16/3$). | $b_{10,2L} = -\frac{1477}{6} - 20(y_1^2+y_2^2) - 2(2y_{S12}^2+y_{S3}^2)$; $16\pi^2\Delta\beta_a^{\mathrm{port}} = \mathbf{0.1956}$ (`489/2500`), $16\pi^2\Delta\beta_b^{\mathrm{port}} = \mathbf{0.0001}$ (`1/10000`). Converged $g_U(M_*) = 0.5005648877$ ($|\delta g/g|=8.44\times 10^{-8}$). |
| **3. One authoritative effective functional (`u2`, `u3`)** | Built ONE single authoritative $V_{\mathrm{eff}}^{\mathrm{auth}}(Y)$ embedding Classes A–D, 2L-portal, 2L-Yukawa, and $Q_3$ MOM$\to\overline{\mathrm{MS}}$ via unique $\mathrm{Spin}(10)$-invariant $(I_4, I_6)$ coefficients; extracted $m_0^2$, $h_{\mathrm{rad}}^{\mathrm{auth}}$, Hessians, and 5D vacua directly from it (+ $\pm 20\%$ $O(I_8)$ envelope). | Direct $n=64$ geodesic differentiation matches analytical Hessians to **`4.12e-8` / `1.13e-8`** ($H_{\mathrm{oct}}=+0.00250955, H_{\mathrm{trip}}=+0.00104582$); $h_{\mathrm{rad}}^{\mathrm{auth}} = 0.337245$ retires legacy proxy; `min_ray = +2.893e-5` ($\pm 20\%$ band `[+2.626e-5, +3.160e-5]`). Order 2 (`M=0.6124 M_*`, `Gamma/M=0.0979`) explicitly classified as selected 1L vertex-dressed truncation (NOT full 2L 1PI). |
| **4. Spectrum provenance, Wilson & relic (`u3`, `u4`)** | Loaded all `23/23` bare roots directly from `archived_action.json` (fixing `Q4_gravity=(1.1,5.3,22.9,97.1)` & `Qs_scalaron=(1.9,10.7,46.3,127.7)`), included sterile `1_S`, DM `1_chi`, & massless/light physical states (`55` states). Matched proton decay at single scale $\mu_G$ with Landau VEV running & freshly solved 2-loop Wilson RG ($A_{R1}=2.884, A_{R2}=2.996$). | Zero near-threshold physical-external `phys+phys` pinch candidates below $2.5\times 10^{-3} M_*$; $\tau_p = \mathbf{1.75\times 10^{36}\text{ to }2.22\times 10^{36}}$ yr ($72.7\times$–$92.7\times$ Super-K); cosmological inputs match live `S135-Z2-EQ` (`chi2=2973.5906`) to **`4.38e-7`** (preserved untouched). DM relic explicitly labeled **CONDITIONAL** on uncomputed native dim-5 pair-portal beta. |
| **5. Publication disposition (`u5`)** | No unrestricted parameter search (`a_y = b_y = 1/16` preserved). Explicit 8-item limitation ledger (`L1..L8`), zero hardcoded `: True` checks (`29/29` zero-bypass checks PASS), Paper I open theorems (`B2-4`, `Q1` `CONDITIONAL_OPEN`; `B1, Q2, Q3, UVC4, UVC6` `OPEN`) preserved strictly. | Master bundle verified with `SHA256SUMS.txt` and bit-for-bit Google Drive backup. |

---

## Five Source-Unified Modules

1. `results/KANON_S135_EQ_UNIFIED_SPECTRUM_AND_BETAS.json` (`src/u1_common_spectrum_and_betas.py`)
2. `results/KANON_S135_EQ_AUTHORITATIVE_FUNCTIONAL_AND_RG.json` (`src/u2_authoritative_potential_and_rg.py`)
3. `results/KANON_S135_EQ_UNIFIED_VACUUM_POLES_AND_THRESHOLDS.json` (`src/u3_unified_vacuum_poles_and_thresholds.py`)
4. `results/KANON_S135_EQ_CONSISTENT_WILSON_JORDAN_RELIC.json` (`src/u4_consistent_wilson_jordan_and_relic.py`)
5. `results/KANON_S135_EQ_SOURCE_UNIFIED_FINAL_VERDICT.json` (`src/u5_final_source_unified_verdict.py`)
