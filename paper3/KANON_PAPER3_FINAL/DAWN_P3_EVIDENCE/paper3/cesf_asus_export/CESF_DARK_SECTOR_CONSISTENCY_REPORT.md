# DAWN Priority Four — CESF Dark-Sector Consistency & ASUS Manifold-Intersection Export

**Generated (UTC):** `2026-12-11T11:48:24.122820+00:00`

## 1. Executive Verdict on `f_SIDM` Branch Degeneracy

- **Classification:** **`GENUINELY_UNCONSTRAINED_BY_EXISTING_LINEAR_COSMOLOGY_AT_FIXED_OMEGA_DM_AND_DNEFF`**
- **7-Dataset Linear $\chi^2$ Span across Active ETHOS Branches ($f_{\mathrm{SIDM}} \in \{0.75, 0.80, 0.90, 1.00\}$ at $\omega_{\mathrm{DM}}=0.120000$):** **`0.1008`** (3014.3446 to 3014.4455).
- **Full Span across $f_{\mathrm{SIDM}} \in [0.00, 1.00]$ at Matched $\Delta N_{\mathrm{eff}}=0.00411$:** **`0.1055`** (3014.3446 to 3014.4501).
- **ETHOS Scattering Ablation ($a_{\mathrm{idm\text{-}dr}}=8.895\times 10^{-6}\,\mathrm{Mpc}^{-1}$ vs $a=0$ at 80/20):** $\Delta\chi^2 = +0.0268$.
- **Dark-Radiation Ablation ($\Delta N_{\mathrm{eff}}=0.00411$ vs $0$):** $\Delta\chi^2 = -0.2770$ (at $\omega_{\mathrm{DM}}=0.120000$) and $\Delta\chi^2 = -0.4681$ (at Paper II matched $\omega_{\mathrm{DM}}=0.1189853$).
- **Matter Transfer Function Deviation $|P_{\mathrm{ETHOS}}/P_{\mathrm{CDM}} - 1|$:** $\le 1.319e-06$ at $k = 10\,\mathrm{Mpc}^{-1}$ and $\le 2.660e-04$ at $k = 100\,\mathrm{Mpc}^{-1}$.
- **$S_8$ Stability:** Identical at **`0.8321`** across all matched-$\Delta N_{\mathrm{eff}}$ branches ($f_{\mathrm{SIDM}} \in [0, 1]$ at $\omega_{\mathrm{DM}}=0.120000$).
- **Conclusion:** $f_{\mathrm{SIDM}}$ is **genuinely unconstrained** (not merely weakly constrained) by existing linear cosmological likelihoods because kinetic decoupling occurs deep in radiation domination ($z_{\mathrm{kd}} = 7.97\times 10^8$, $T_{\mathrm{vis,kd}} = 187.15\,\mathrm{keV}$, $k_{\mathrm{DAO}} \sim 8.7\times 10^3\,h/\mathrm{Mpc}$). Linear cosmology constrains only total $\omega_{\mathrm{DM,tot}}$ and $\Delta N_{\mathrm{eff}}$; discrimination on $f_{\mathrm{SIDM}}$ arises exclusively from non-linear galactic halo dynamics.

## 2. Individual Branch 7-Dataset Likelihoods & Derived Cosmology

| Branch | $\omega_{\mathrm{DM,tot}}$ | $f_{\mathrm{SIDM}}$ | $\omega_{\mathrm{SIDM}}$ | $\omega_{\mathrm{PeV}}$ | $\Delta N_{\mathrm{eff}}$ | $\chi^2_{\mathrm{tot}}$ | Planck hi-$\ell$ | DESI DR2 | $S_8$ | $r_s^{\mathrm{drag}}$ (Mpc) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0p120_PurePeV_0_dNeff0` | 0.120000 | 0.00 | 0.00000 | 0.12000 | 0.00000 | **3014.7271** | 617.088 | 28.9195 | 0.8324 | 147.128 |
| `0p120_PurePeV_0_dNeff0p00411` | 0.120000 | 0.00 | 0.00000 | 0.12000 | 0.00411 | **3014.4501** | 616.431 | 29.3149 | 0.8321 | 147.107 |
| `0p120_ETHOS_80_a0_dNeff` | 0.120000 | 0.80 | 0.09600 | 0.02400 | 0.00411 | **3014.3911** | 616.387 | 29.3150 | 0.8321 | 147.107 |
| `0p120_ETHOS_75_25_active` | 0.120000 | 0.75 | 0.09000 | 0.03000 | 0.00411 | **3014.3446** | 616.338 | 29.3149 | 0.8321 | 147.107 |
| `0p120_ETHOS_80_20_active` | 0.120000 | 0.80 | 0.09600 | 0.02400 | 0.00411 | **3014.4179** | 616.416 | 29.3149 | 0.8321 | 147.107 |
| `0p120_ETHOS_90_10_active` | 0.120000 | 0.90 | 0.10800 | 0.01200 | 0.00411 | **3014.4455** | 616.443 | 29.3149 | 0.8321 | 147.107 |
| `0p120_ETHOS_100_0_active` | 0.120000 | 1.00 | 0.12000 | 0.00000 | 0.00411 | **3014.4246** | 616.422 | 29.3149 | 0.8321 | 147.107 |
| `0p118985_PurePeV_0_dNeff0` | 0.118985 | 0.00 | 0.00000 | 0.11899 | 0.00000 | **2973.5768** | 586.847 | 18.0325 | 0.8207 | 147.397 |
| `0p118985_ETHOS_80_20_active` | 0.118985 | 0.80 | 0.09519 | 0.02380 | 0.00411 | **2973.1087** | 586.135 | 18.2880 | 0.8204 | 147.376 |

## 3. Native CLASS ETHOS Transfer-Function Ratios $P_{\mathrm{ETHOS}}(k)/P_{\mathrm{CDM,matched\text{-}\Delta N_{\mathrm{eff}}}}(k)$ at $z=0$

| Branch | $k=0.1$ | $k=1.0$ | $k=5.0$ | $k=10.0$ | $k=30.0$ | $k=60.0$ | $k=100.0\,\mathrm{Mpc}^{-1}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `f_SIDM_75` | 0.9999950 | 0.9999977 | 0.9999899 | 0.9999988 | 0.9999859 | 0.9999821 | 0.9997435 |
| `f_SIDM_80` | 0.9999946 | 0.9999979 | 0.9999895 | 0.9999988 | 0.9999858 | 0.9999838 | 0.9997405 |
| `f_SIDM_90` | 0.9999945 | 0.9999978 | 0.9999896 | 0.9999988 | 0.9999860 | 0.9999831 | 0.9997390 |
| `f_SIDM_100` | 0.9999941 | 0.9999983 | 0.9999897 | 0.9999987 | 0.9999858 | 0.9999826 | 0.9997340 |

## 4. Exact Microscopic-to-Cosmological Mapping for ASUS CESF Manifold Intersection

| Quantity | Value | Provenance / Notes |
|---|---|---|
| $m_D$ (Dirac SIDM mass) | `30.0` GeV | CB6B/CB80 calibrated EFT lock |
| $m_V$ (dark photon mediator) | `23.435159` MeV | CB6B/CB80 calibrated EFT lock |
| $\alpha_D$ (dark fine-structure) | `0.001562344` | $\kappa = \alpha_D m_D / m_V = 2.000$ |
| $g_{\mathrm{cog}}$ | `0.011661044` | Heavy parent $\Sigma_{1,2}$ cogenesis coupling |
| $M_1, M_2$ | `4.50e12, 4.64e12` GeV | Heavy scalar parent masses |
| $\xi_{\mathrm{RH,dark}}$ / $\xi_{\mathrm{idr},0}$ | `0.257993` / `0.134359` | Reheating & $z=0$ dark-to-photon temperature ratio |
| $\Delta N_{\mathrm{eff},f}$ / $\Delta N_{\mathrm{eff},\nu}$ / Total | `0.002511` / `0.001601` / **`0.004112`** | Free-streaming Dirac $f$ (4 dof) + Weyl $\nu_L$ |
| $a_{\mathrm{idm\text{-}dr}}$ ($n=4$) | `8.89490553e-06` $\mathrm{Mpc}^{-1}$ | Algebraically invariant across $f_{\mathrm{SIDM}}$ and $\omega_{\mathrm{DM,tot}}$ |
| $z_{\mathrm{kd}}$ / $T_{\mathrm{vis,kd}}$ | `7.968e+08` / `187.15` keV | Deep in radiation domination ($k_{\mathrm{DAO}} \sim 8.7\times 10^3\,h/\mathrm{Mpc}$) |

### Born Yukawa Transfer Cross-Section Diagnostics ($\kappa = \alpha_D m_D / m_V = 2.000$)

| Velocity $v$ (km/s) | $R = m_D v / m_V$ | $\beta = 2\alpha_D m_V / (m_D v^2)$ | Born $\sigma_T / m_D$ ($\mathrm{cm}^2/\mathrm{g}$) |
|---:|---:|---:|---:|
| 10 | 0.0427 | 2193.7882 | 0.6648 |
| 30 | 0.1281 | 243.7542 | 0.6521 |
| 50 | 0.2135 | 87.7515 | 0.6279 |
| 100 | 0.4270 | 21.9379 | 0.5322 |
| 300 | 1.2810 | 2.4375 | 0.1731 |
| 1000 | 4.2700 | 0.2194 | 0.0081 |
| 1500 | 6.4051 | 0.0975 | 0.0022 |
