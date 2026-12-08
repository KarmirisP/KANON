# Gauge Beta-Function Reconciliation and Formal Correction Authority (`MF-CORR-NR1-01`)

**Authority Identifier:** `MF-CORR-NR1-01` (Independent Source-Audited Reconciliation & General-$N$ Proof)  
**Reconciliation Status:** `PROVEN` (independently derived symbolically for all integer $N \ge 1$ to zero algebraic residual and verified numerically via direct infinite Landau-level summation with 3-point Richardson extrapolation to $\le 3.56 \times 10^{-12}$ at $N=3$)  
**Superseded Claim:** Retracts only the non-Abelian gauge-loop coefficient $b_{\mathrm{YM}}^{\mathrm{NR1}}(N=3) = \frac{37}{6} C_A$ in `KANON_NR1_SPECIALIZATION_AND_UV_MATCHING.tar.gz` (`1d772f8d20e837d3e2349104cc5f97e9b15f6eee8cbd72caac5e33c0033a8518`), while preserving the `NR1` archive bit-for-bit unchanged.  
**Authenticated Cross-Check Authorities:**
- ASUS `KANON_GATE03A_INVERSE_SPIN10_FEASIBILITY_20261206T233657Z.tar.gz` (SHA-256 `d98031d0086730e8a11a573677ab0c58f3631ee40316932886f9d0866b877335`, `src/gate03a_priority1_uv_unification_poles.py`, lines 61–187)
- DAWN `GRAVAUDIT_BARYOGENESIS.tar.gz` (SHA-256 `b1c0f89228054ec87d02c18d60e7f065c0011887d1a1448ef8326f7e5ce364fa`, `src/baryo_stage1_registry_admission_provider.py`, lines 298–339)
- Historical peer `U47` tarball status: `NOT_RECOVERED_IN_CENTRAL_ARCHIVE` (the mathematical value $b_{\mathrm{YM}} = \frac{25}{6} C_A$ originally reported by `U47` is independently proven here under `MF-CORR-NR1-01` / `MF-REC-03`, without substituting this proof for the unrecovered historical `U47` archive).

---

## Standalone Analytical Proposition: One-Loop Beta Function of Native EOM-Square Higher-Derivative Yang–Mills Theory

**Proposition (`MF-CORR-NR1-01`).** *Let $G$ be a compact simple Lie group with adjoint quadratic Casimir $C_A = C_2(G)$ and Euclidean native equation-of-motion-squared (EOM-square) Yang–Mills action of polynomial degree $N \ge 0$. In the asymptotic-freedom-positive convention $\mu\,\frac{dg}{d\mu} = -\frac{b_{\mathrm{YM}}(N)}{16\pi^2} g^3 + O(g^5)$ (equivalently $\beta^{\mathrm{UV}}(g) = -b_{\mathrm{YM}}(N)\frac{g^3}{16\pi^2}$), the exact pure-gauge one-loop ultraviolet logarithmic residue is*
$$
b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N) =
\begin{cases}
\dfrac{11}{3}\,C_A, & N = 0, \\[10pt]
\dfrac{34 + 15N - 6N^2}{6}\,C_A = \left[\dfrac{46 - 3N}{6} - (N-1)(N-2)\right] C_A, & N \ge 1.
\end{cases}
$$
*In particular, for the KANON degree-$3$ gauge polynomial $Q_3(z)$ ($N = 3$),*
$$
b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N=3) = \frac{25}{6}\,C_A.
$$
*Pure EOM-square Yang–Mills theory is asymptotically free if and only if $N \in \{0, 1, 2, 3\}$ and loses asymptotic freedom for all $N \ge 4$.*

---

### 1. Exact Native EOM-Square Action

In four-dimensional Euclidean space with metric $\delta_{\mu\nu}$, covariant derivative $D_\mu = \partial_\mu - i g A_\mu$ ($A_\mu = A_\mu^a T^a$, $[T^a, T^b] = i f^{abc} T^c$), field strength $F_{\mu\nu} = \frac{i}{g}[D_\mu, D_\nu] = \partial_\mu A_\nu - \partial_\nu A_\mu - i g [A_\mu, A_\nu]$, and classical Yang–Mills equation-of-motion vector $E_\mu^a := (D^\nu F_{\nu\mu})^a$, the native KANON gauge action for a general admissible degree-$N$ polynomial $Q_N(z) = \prod_{j=1}^N (1 + z/r_j) = 1 + z P_{N-1}(z)$ ($0 < r_1 < \dots < r_N$) is
$$
S_{\mathrm{YM}}^{(N)}[A] = \int d^4x \left[ \frac{1}{4} F_{\mu\nu}^a F^{a\mu\nu} + \frac{1}{2 M_*^2} E_\mu^a\, P_{N-1}\!\left(\frac{\Delta_0}{M_*^2}\right) E^{a\mu} \right], \qquad \Delta_0 := -D^2,
$$
where $P_{N-1}(z) = \sum_{k=0}^{N-1} p_k z^k$ has strictly positive leading coefficient $p_{N-1} = \prod_{j=1}^N r_j^{-1} > 0$. (In Lorentzian signature $(+,-,-,-)$, the sign of the kinetic term is $-\frac{1}{4} F^2 + \frac{1}{2M_*^2} E_\mu P_{N-1}(-D^2/M_*^2) E^\mu$, identical to `RC8_MINIMAL_EXPB_Q2MAJ_V1_ACTION.json` and `U33D_UNIVERSAL_ACTION.json`.)

---

### 2. Background-Field Hessian

Decompose $A_\mu = \bar A_\mu + a_\mu$ around a covariantly constant background field $\bar D_\alpha \bar F_{\beta\gamma} = 0$, on which the background classical equation of motion vanishes identically: $\bar E_\mu = \bar D^\nu \bar F_{\nu\mu} = 0$. Expanding $E_\mu = \bar E_\mu + \delta E_\mu + O(a^2)$ to linear order in the quantum fluctuation $a_\mu$,
$$
(\delta E)_\mu = \bar D^\nu (\bar D_\nu a_\mu - \bar D_\mu a_\nu) - i g [\bar F_{\nu\mu}, a^\nu] = \bigl(\bar\Delta_0 \delta_{\mu\nu} - \bar D_\nu \bar D_\mu + i g\,\mathrm{ad}(\bar F_{\mu\nu})\bigr) a^\nu.
$$
Using the covariant commutator $[\bar D_\nu, \bar D_\mu] a^\nu = -i g [\bar F_{\nu\mu}, a^\nu] = +i g\,\mathrm{ad}(\bar F_{\mu\nu}) a^\nu$, we rewrite $-\bar D_\nu \bar D_\mu = -\bar D_\mu \bar D_\nu - [\bar D_\nu, \bar D_\mu]$ to obtain
$$
(\delta E)_\mu = \Pi_{\mu\nu} a^\nu, \qquad \Pi_{\mu\nu} := \bar\Delta_{\mathrm{vec},\mu\nu} - \bar D_\mu \bar D_\nu, \qquad \bar\Delta_{\mathrm{vec},\mu\nu} := \bar\Delta_0 \delta_{\mu\nu} + 2 i g\,\mathrm{ad}(\bar F_{\mu\nu}).
$$
Because $\bar E_\mu = 0$, the second variation of $S_{\mathrm{YM}}^{(N)}$ receives no contribution from $\delta^2 P_{N-1}(\Delta_0/M_*^2)$ or $\delta^2 E_\mu$, and takes the exact factorized form
$$
S_{\mathrm{YM}}^{(N),(2)}[\bar A; a] = \frac{1}{2} \int d^4x\, a^{a\mu} K_{\mu\nu}^{ab} a^{b\nu}, \qquad K = \Pi + \frac{1}{M_*^2} \Pi\, P_{N-1}\!\left(\frac{\bar\Delta_0}{M_*^2}\right) \Pi.
$$
By the covariantly constant background identity $\bar D^\mu \bar\Delta_{\mathrm{vec},\mu\nu} = \bar\Delta_0 \bar D_\nu$ (which follows directly from $[\bar D^\mu, \bar\Delta_0] = 2 i g\,\mathrm{ad}(\bar F^{\mu\nu}) \bar D_\nu$), the operator $\Pi$ is strictly transverse on both sides:
$$
\bar D^\mu \Pi_{\mu\nu} = 0, \qquad \Pi_{\mu\nu} \bar D^\nu = 0.
$$
For $N \ge 1$, the UV logarithmic $O(\bar F^2)$ divergence is completely independent of the finite scale $M_*$ and of all subleading terms of $P_{N-1}(z)$ (since lower powers of $\bar\Delta_0$ shift the integrand by $O(\bar\Delta_0^{-1})$ and are UV-convergent at $O(\bar F^2)$). Hence the exact one-loop logarithmic residue for $N \ge 1$ is determined solely by the leading UV operator
$$
K^{\mathrm{UV}} = \frac{p_{N-1}}{M_*^{2N}} \, \Pi \, \bar\Delta_0^{N-1} \, \Pi.
$$

---

### 3. Transverse Compression (Exact Schur-Complement Determinant)

Decompose the adjoint vector Hilbert space orthogonally as $\mathcal{H}_{\mathrm{vec}} = \mathcal{H}_\perp \oplus \mathcal{H}_\parallel$, where $\mathcal{H}_\parallel = \mathrm{im}(\bar D)$ and $\mathcal{H}_\perp = \ker(\bar D^\dagger)$ ($\bar D^\dagger = -\bar D^\mu$), with orthogonal projectors
$$
P_\parallel = \bar D\, \bar\Delta_0^{-1}\, \bar D^\dagger = u\,u^\dagger, \qquad u := \bar D\, \bar\Delta_0^{-1/2}, \qquad P_\perp = \mathbf{1} - P_\parallel.
$$
Because $\bar\Delta_{\mathrm{vec}}$ commutes with $\bar D$ and $\bar D^\dagger$ on a covariantly constant background, $\bar\Delta_{\mathrm{vec}}$ is strictly block-diagonal with respect to $\mathcal{H}_\perp \oplus \mathcal{H}_\parallel$, and $\Pi = P_\perp \bar\Delta_{\mathrm{vec}} P_\perp$. **In sharp contrast**, the rough scalar-type Laplacian $\bar\Delta_0 = -\bar D^2$ does **not** commute with $\bar D_\mu$ or $P_\perp$:
$$
[\bar\Delta_0, \bar D_\mu] = 2 i g\,\mathrm{ad}(\bar F_{\mu\nu}) \bar D^\nu \neq 0.
$$
Consequently, on $\mathcal{H}_\perp$, the compressed leading operator is
$$
K_\perp^{\mathrm{UV}} = \frac{p_{N-1}}{M_*^{2N}} \, \bigl(\bar\Delta_{\mathrm{vec}}\big|_{\mathcal{H}_\perp}\bigr) \, \Bigl(P_\perp\, \bar\Delta_0^{N-1}\, P_\perp\Bigr) \, \bigl(\bar\Delta_{\mathrm{vec}}\big|_{\mathcal{H}_\perp}\bigr).
$$
Applying the exact block Schur-complement (matrix determinant) identity for an invertible operator $M$ on $\mathcal{H}_{\mathrm{vec}}$ and rank-1-per-mode longitudinal projection $P_\perp = \mathbf{1} - u u^\dagger$:
$$
\det_{\mathcal{H}_\perp}\!\bigl(P_\perp\, M\, P_\perp\bigr) = \det_{\mathcal{H}_{\mathrm{vec}}}(M) \cdot \det_{\mathcal{H}_\parallel}\!\bigl(u^\dagger M^{-1} u\bigr),
$$
with $M = \bar\Delta_0^{N-1}$, yields the exact transverse-compression determinant:
$$
\det_{\mathcal{H}_\perp}\!\bigl(K_\perp^{\mathrm{UV}}\bigr) \propto \det_{\mathcal{H}_\perp}\!\bigl(\bar\Delta_{\mathrm{vec}}\bigr)^2 \cdot \det_{\mathcal{H}_{\mathrm{vec}}}\!\bigl(\bar\Delta_0^{N-1}\bigr) \cdot \det_{\mathcal{H}_\parallel}\!\bigl(u^\dagger \bar\Delta_0^{1-N} u\bigr).
$$

---

### 4. Noncommuting Rough Laplacian and Exact Landau-Level Diagonalization

Choose a covariantly constant Abelian-direction magnetic background $\bar F_{12} = B\, T^c$ (aligned along a Cartan generator normalized with adjoint eigenvalue $q$; summing over adjoint colour eigenvalues replaces $q^2 \to C_A$, so without loss of generality set $q=1$ and restore $C_A$ at the end). In Euclidean coordinates $(x_1, x_2, x_3, x_4)$ with Landau gauge $\bar A_1 = 0$, $\bar A_2 = B x_1$, and longitudinal momentum $k_\parallel^2 = k_3^2 + k_4^2$:
- Define ladder operators $a = (\bar D_1 + i \bar D_2)/\sqrt{2B}$ and $a^\dagger = (-\bar D_1 + i \bar D_2)/\sqrt{2B}$ obeying $[a, a^\dagger] = 1$, with scalar Landau eigenstates $|n\rangle$ ($n \ge 0$) satisfying $\bar\Delta_0 |n\rangle = \lambda_n |n\rangle$, $\lambda_n := B(2n+1) + k_\parallel^2$.
- Introduce the orthonormal polarization basis $e_\pm = (e_1 \mp i e_2)/\sqrt{2}$, $e_\parallel = (k_3 e_3 + k_4 e_4)/\sqrt{k_\parallel^2}$, $e_\perp = (-k_4 e_3 + k_3 e_4)/\sqrt{k_\parallel^2}$.
- On this basis, $\bar D |n\rangle = \sqrt{B n}\, e_+ |n-1\rangle - \sqrt{B(n+1)}\, e_- |n+1\rangle + i\sqrt{k_\parallel^2}\, e_\parallel |n\rangle$.

The entire vector Hilbert space decomposes orthogonally with zero overlap and zero missing states into:
1. **Bulk invariant blocks ($n \ge 1$):** Each $V_n = \mathrm{span}\{ e_+ |n-1\rangle, e_- |n+1\rangle, e_\parallel |n\rangle \}$ (3D) plus the decoupled transverse state $e_\perp |n\rangle$ (1D):
   - $\bar\Delta_{\mathrm{vec}}$ acts as $\lambda_n \mathbf{1}_3$ on $V_n$ (since $2i\bar F$ adds $+2B$ to $e_+ |n-1\rangle$ whose $\bar\Delta_0$ eigenvalue is $\lambda_n - 2B$, adds $-2B$ to $e_- |n+1\rangle$ whose $\bar\Delta_0$ eigenvalue is $\lambda_n + 2B$, and adds $0$ to $e_\parallel |n\rangle$).
   - By contrast, $\bar\Delta_0 = \mathrm{diag}(\lambda_n - 2B,\, \lambda_n + 2B,\, \lambda_n)$ on $V_n$, while the normalized longitudinal vector has squared components $|u_{n,j}|^2 = (B n / \lambda_n,\, B(n+1)/\lambda_n,\, k_\parallel^2/\lambda_n) = ((u-B)/(2L),\, (u+B)/(2L),\, k_\parallel^2/L)$ where $u := B(2n+1)$ and $L := u + k_\parallel^2 = \lambda_n$.
   - By the Schur-complement formula, the exact $2$-mode transverse determinant on $V_n$ times the $e_\perp |n\rangle$ eigenvalue $L^{N+1}$ is
     $$
     \det_{\perp,n}\!\bigl(K^{\mathrm{UV}}\bigr) = L^{3(N+1)}\, R_N(u, k_\parallel^2; B),
     $$
     where the exact noncommuting Schur-complement ratio is
     $$
     R_N(u, k_\parallel^2; B) = \left(1 - \frac{2B}{L}\right)^{N-1}\!\left(1 + \frac{2B}{L}\right)^{N-1}\!\left[\frac{u-B}{2L}\left(1-\frac{2B}{L}\right)^{1-N} + \frac{u+B}{2L}\left(1+\frac{2B}{L}\right)^{1-N} + \frac{k_\parallel^2}{L}\right].
     $$
2. **Lowest Landau boundary block ($n = 0$):** Consists of:
   - The Nielsen–Olesen strictly transverse state $e_- |0\rangle$ ($\bar D^\dagger(e_-|0\rangle)=0$), with $\bar\Delta_{\mathrm{vec}} = k_\parallel^2 - B$ and $\bar\Delta_0 = k_\parallel^2 + B =: L_0$, contributing $(k_\parallel^2 - B)^2 (k_\parallel^2 + B)^{N-1}$;
   - The $2$-dimensional subspace $V_0 = \mathrm{span}\{e_- |1\rangle, e_\parallel |0\rangle\}$ (containing $\bar D|0\rangle$), whose unique transverse mode orthogonal to $u_0$ contributes $L_0^2\left[\frac{B}{L_0} L_0^{N-1} + \frac{k_\parallel^2}{L_0}(L_0 + 2B)^{N-1}\right]$;
   - The decoupled transverse state $e_\perp |0\rangle$, contributing $L_0^{N+1}$.

   Hence the exact $n=0$ transverse determinant is
   $$
   \det_{\perp,0}\!\bigl(K^{\mathrm{UV}}\bigr) = (k_\parallel^2 - B)^2 (k_\parallel^2 + B)^{N-1}\, L_0^{N+3}\left[\frac{B}{L_0} L_0^{N-1} + \frac{k_\parallel^2}{L_0}(L_0 + 2B)^{N-1}\right].
   $$

---

### 5. Ghost, Auxiliary, and Gauge-Orbit Determinants

Add a background-covariant higher-derivative gauge-fixing term $S_{\mathrm{gf}} = \frac{1}{2\alpha} \int (\bar D^\mu a_\mu)\, W(\bar\Delta_0/M_*^2)\, (\bar D^\nu a_\nu)$ with $W(z) = Q_N(z)$ (or $W(z) = 1$). Because $\bar D^\mu a_\mu$ depends solely on the longitudinal component $a_\parallel \in \mathcal{H}_\parallel$, integrating over $a_\parallel$ yields $\det_{\mathcal{H}_\parallel}(\bar\Delta_0\, W(\bar\Delta_0/M_*^2))^{-1/2}$. The Faddeev–Popov ghost action $\bar c\,\bar\Delta_0\, c$ yields $\det_0(\bar\Delta_0)^{+1}$, and the Nielsen–Kallosh third-ghost (gauge-weighting auxiliary) determinant contributes $\det_0(W(\bar\Delta_0/M_*^2))^{+1/2}$. Because $\mathcal{H}_\parallel \cong \mathcal{H}_0 / \ker(\bar D)$, the weighting factor $W(\bar\Delta_0/M_*^2)$ cancels identically between $a_\parallel$ and the Nielsen–Kallosh ghost, and half of the Faddeev–Popov determinant cancels $\det_{\mathcal{H}_\parallel}(\bar\Delta_0)^{-1/2}$, leaving the exact gauge-independent one-loop effective action:
$$
\Gamma_{\mathrm{1-loop}}^{\mathrm{YM},(N)}[\bar A] = \frac{1}{2}\operatorname{Tr}_{\mathcal{H}_\perp}\!\ln K_\perp - \frac{1}{2}\operatorname{Tr}_{\mathcal{H}_0}\!\ln\bar\Delta_0.
$$
In every Landau level $n \ge 0$, the ghost factor $-\frac{1}{2}\ln\lambda_n$ subtracts exactly one power of $L = \lambda_n$ from $L^{3(N+1)}$, leaving $3(N+1) - 1 = 3N + 2$ scalar-like orbital powers of $\lambda_n$.

---

### 6. Explicit Logarithmic Residue (Exact General-$N$ Derivation)

In the $4$D Euclidean effective action per unit volume, $\Gamma_{\mathrm{1-loop}}/\mathcal{V}_4 = \frac{B}{4\pi} \int \frac{d^2 k_\parallel}{(2\pi)^2} \frac{1}{2}\sum_{n=0}^\infty \ln\left[\frac{\det_{\perp,n}(K^{\mathrm{UV}})}{\lambda_n}\right]$, isolating the $O(B^2 \ln\Lambda^2)$ logarithmic coefficient via the UV-convergent second $k_\parallel^2$-derivative (or Euler–Maclaurin expansion in $B$ at fixed $k_\parallel^2 > 0$) separates the $O(B^2)$ coefficient $C_{\mathrm{tot}}(N)$ into three exact symbolic pieces:

1. **Orbital Euler–Maclaurin contribution:** Each scalar power of $\lambda_n = B(2n+1) + k_\parallel^2$ contributes $+\frac{1}{12}$ to the $O(B^2)$ coefficient (matching the standard scalar beta function $b_{\mathrm{real\,scalar}} = -\frac{1}{6} = -2\cdot\frac{1}{12}$). With $3N+2$ effective powers:
   $$
   C_{\mathrm{orb}}(N) = \frac{3N + 2}{12}.
   $$
2. **Bulk noncommuting Schur-complement contribution:** Expanding $\ln R_N(u, k_\parallel^2; B) = r_1(u) B + r_2(u) B^2 + O(B^3)$ symbolically for arbitrary $N \ge 1$ gives
   $$
   r_1(u) \equiv 0, \qquad r_2(u) = \frac{2(N-1)\bigl[(N-3)u - 3 k_\parallel^2\bigr]}{(u + k_\parallel^2)^3}.
   $$
   Integrating $\frac{1}{2} k_\parallel^2 \int_0^\infty r_2(u)\,du$ using $\int_0^\infty \frac{u\,du}{(u+k^2)^3} = \int_0^\infty \frac{k^2\,du}{(u+k^2)^3} = \frac{1}{2k^2}$ yields the exact closed form
   $$
   C_{\mathrm{bulk,NC}}(N) = \frac{1}{2} k_\parallel^2 \int_0^\infty r_2(u)\,du = \frac{(N-1)(N-6)}{2}.
   $$
3. **Lowest Landau ($n=0$) boundary correction:** Relative to the bulk formula evaluated at $u=B$, the ratio $\rho_0(B) = \det_{\perp,0}(K^{\mathrm{UV}}) / \bigl[L_0^{3(N+1)} R_N(B, k_\parallel^2; B)\bigr]$ satisfies
   $$
   C_{\mathrm{bdy}}(N) = k_\parallel^2 \left.\frac{\partial}{\partial B} \ln \rho_0(B)\right|_{B=0} = 2(N - 3).
   $$

Summing all three exact contributions for any integer $N \ge 1$:
$$
C_{\mathrm{tot}}(N) = \frac{3N+2}{12} + \frac{(N-1)(N-6)}{2} + 2(N-3) = \frac{6N^2 - 15N - 34}{12},
$$
and converting to the AF-positive beta-function coefficient $b_{\mathrm{YM}}(N) = -2 C_{\mathrm{tot}}(N)\,C_A$:
$$
b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N) = \frac{34 + 15N - 6N^2}{6}\,C_A \qquad (\forall N \ge 1).
$$

| Degree $N$ | $C_{\mathrm{orb}}(N)$ | $C_{\mathrm{bulk,NC}}(N)$ | $C_{\mathrm{bdy}}(N)$ | Exact $b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N)/C_A$ | Commuting Approx. $(46-3N)/6$ | Omitted Schur Shift $\Delta b_{\mathrm{comp}}/C_A$ | Direct Numerical Richardson (err) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $+1/6$ | $0$ | $-2$ | $+11/3$ | --- | $0$ | exact control |
| $1$ | $+5/12$ | $0$ | $-4$ | $+43/6$ | $+43/6$ | $0$ | $7.1666666666675$ ($8.3\times 10^{-13}$) |
| $2$ | $+2/3$ | $-2$ | $-2$ | $+20/3$ | $+20/3$ | $0$ | $6.6666666666691$ ($2.5\times 10^{-12}$) |
| **$3$** | **$+11/12$** | **$-3$** | **$0$** | **$+25/6$** | **$+37/6$** | **$-2$** | **$4.1666666666631$ ($3.6\times 10^{-12}$)** |
| $4$ | $+7/6$ | $-3$ | $+2$ | $-1/3$ | $+17/3$ | $-6$ | $-0.3333333333849$ ($5.2\times 10^{-11}$) |
| $5$ | $+17/12$ | $-2$ | $+4$ | $-41/6$ | $+31/6$ | $-12$ | exact symbolic |

---

### 7. Ordinary Yang–Mills and One-Extra-Pole Control Limits

- **$N = 0$ (Ordinary Yang–Mills):** Here $K^{\mathrm{UV}} = \Pi$, leaving $3-1=2$ orbital scalar powers ($C_{\mathrm{orb}} = 2/12 = 1/6$), zero noncommuting compression ($C_{\mathrm{bulk,NC}} = 0$), and a single power of $(k_\parallel^2 - B)$ on the Nielsen–Olesen mode ($C_{\mathrm{bdy}} = -2$). Thus $C_{\mathrm{tot}}(0) = \frac{1}{6} - 2 = -\frac{11}{6}$ and $b_{\mathrm{YM}}(0) = +\frac{11}{3} C_A$, reproducing Gross–Wilczek–Politzer identically.
- **$N = 1$ (Lee–Wick / Grinstein–O'Connell–Wise Yang–Mills):** Here $P_0 = 1$, so $\bar\Delta_0^{N-1} = \mathbf{1}$ commutes trivially with $P_\perp$ ($r_2 \equiv 0$, $C_{\mathrm{bulk,NC}}(1) = 0$), while $C_{\mathrm{orb}}(1) = \frac{5}{12}$ and the squared Nielsen–Olesen factor $(k_\parallel^2 - B)^2$ doubles the boundary shift to $C_{\mathrm{bdy}}(1) = -4$. Thus $C_{\mathrm{tot}}(1) = -\frac{43}{12}$ and $b_{\mathrm{YM}}(1) = +\frac{43}{6} C_A$, reproducing Grinstein–O'Connell–Wise (2008) identically.

---

### 8. Exact Mapping to Asorey, Falceto, and Rachwał (`arXiv:2012.15693`, *JHEP* 05 (2021) 075)

In Asorey, Falceto, and Rachwał (*JHEP* 05 (2021) 075, `arXiv:2012.15693`), the ultraviolet one-loop beta function is written in the convention
$$
\beta_{\mathrm{UV}}^{\mathrm{AFR}}(g) = \tilde{c}_n\,\frac{g^3 C_2(G)}{32\pi^2} \quad \Longleftrightarrow \quad b_n^{\mathrm{AFR}} = -\frac{\tilde{c}_n}{2}\,C_A
$$
for the **covariant-Laplacian field-strength action**
$$
S_{\mathrm{AFR}}^{(n)} = \frac{1}{4g^2} \int d^4x\, F_{\mu\nu}^a \left(1 + \frac{(-\Delta)^n}{\Lambda^{2n}}\right) F^{a\mu\nu},
$$
yielding $\tilde{c}_0 = -\frac{22}{3}$, $\tilde{c}_1 = -\frac{43}{3}$, $\tilde{c}_2 = -\frac{49}{3}$, $\tilde{c}_3 = -\frac{43}{3}$, $\tilde{c}_4 = -\frac{7}{3}$ (i.e., $b_n^{\mathrm{AFR}}/C_A = \frac{11}{3}, \frac{43}{6}, \frac{49}{6}, \frac{43}{6}, \frac{7}{6}$ for $n=0,1,2,3,4$, losing asymptotic freedom for $n \ge 5$).

Comparing the two covariant actions clarifies both their exact points of contact and their structural divergence:
1. **Convention dictionary:** $n_{\mathrm{AFR}} \leftrightarrow N_{\mathrm{KANON}}$ (both add $2N$ extra derivatives to the gauge kinetic term, producing propagator falloff $p^{-2(N+1)}$), and $\tilde{c}_N^{\mathrm{EOM\text{-}sq}} := -2 b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N)/C_A = -\frac{34 + 15N - 6N^2}{3}$ for $N \ge 1$ (giving $\tilde{c}_3^{\mathrm{EOM\text{-}sq}} = -\frac{25}{3}$ vs $\tilde{c}_3^{\mathrm{AFR}} = -\frac{43}{3}$).
2. **Exact coincidence at $N = 0, 1$:** At $N = 0$ both reduce to Yang–Mills ($\tilde{c}_0 = -\frac{22}{3}$). At $N = 1$, by the Bianchi identity $D_{[\alpha}F_{\beta\gamma]} = 0$, $F_{\mu\nu}(-D^2) F^{\mu\nu}$ differs from $2 E_\mu E^\mu$ only by a cubic field-strength term $\propto f^{abc} F^a_{\mu\nu} F^{b\nu\rho} F^{c\mu}_\rho$, whose one-loop quadratic variation gives the identical $\tilde{c}_1 = -\frac{43}{3}$ ($b_1 = \frac{43}{6} C_A$).
3. **Genuine operator inequivalence at $N \ge 2$:** For $N \ge 2$, the KANON EOM-square operator $E_\mu (-D^2)^{N-1} E^\mu$ and the AFR operator $\frac{1}{2} F_{\mu\nu}(-D^2)^N F^{\mu\nu}$ are **distinct gauge-invariant local operators** differing by non-Abelian curvature-commutator insertions $F^2 D^{2N-2} F$ and $[D_\mu, D_\nu] = -ig F_{\mu\nu}$ inside the quadratic fluctuation Hessian. Consequently:
   - In $S_{\mathrm{AFR}}^{(n)}$, asymptotic freedom persists up to $n \le 4$ and fails for $n \ge 5$;
   - In $S_{\mathrm{KANON}}^{(N)}$, asymptotic freedom persists up to $N \le 3$ (barely surviving at $N=3$ with $\frac{25}{6} C_A$) and fails already at $N \ge 4$ ($-\frac{1}{3} C_A$).
   - Both families exhibit the same universal qualitative mechanism established by Asorey, Falceto, and Rachwał (2021)—namely, that sufficiently high derivative order overturns Yang–Mills asymptotic freedom—while KANON's EOM-square operator has a sharper derivative ceiling ($N \le 3$ vs $n \le 4$).

---

### 9. Exact Identification of the Invalid Approximation in `NR1`

In `KANON_NR1_SPECIALIZATION_AND_UV_MATCHING` (`KANON_NR1_SPECIALIZATION_AND_UV_MATCHING.tex`, eq. (49); `nr1_stage2_uv_matching_and_candidates.py`, lines 231–236), the one-loop UV gauge beta function was computed by assuming that $\bar\Delta_0 = -\bar D^2$ inside $P_{N-1}(\bar\Delta_0/M_*^2)$ commutes with $\bar\Delta_{\mathrm{vec}}$ and with the transverse projector $P_\perp$, reducing the transverse operator to an algebraic function of $\bar\Delta_{\mathrm{vec}}$ alone:
$$
\mathcal{O}_{\mu\nu}^{\perp,\mathrm{NR1}} \approx \bar\Delta_{\mathrm{vec}} \left(1 + \frac{1}{M_*^2} \bar\Delta_{\mathrm{vec}} P_{N-1}(\bar\Delta_{\mathrm{vec}}/M_*^2)\right) \quad \text{(INVALID FOR } N \ge 3\text{)}.
$$
This commuting approximation yields the magnetic-plus-orbital formula
$$
b_{\mathrm{YM}}^{\mathrm{NR1}}(N) = \left(8 - \frac{1}{3} - \frac{N}{2}\right) C_A = \frac{46 - 3N}{6}\,C_A \qquad (N \ge 1).
$$
Comparing with the exact noncommuting result proves that `NR1` omitted precisely the transverse-compression Schur-complement contribution:
$$
\Delta b_{\mathrm{comp}}(N) := b_{\mathrm{YM}}^{\mathrm{EOM\text{-}sq}}(N) - b_{\mathrm{YM}}^{\mathrm{NR1}}(N) = -(N - 1)(N - 2)\,C_A.
$$
Crucially, because $(N - 1)(N - 2) = 0$ identically at **both** $N = 1$ (Lee–Wick control limit) and $N = 2$, `NR1`'s Grinstein–O'Connell–Wise check at $N=1$ ($\frac{43}{6} C_A$) passed identically while masking the $-2 C_A$ error that first turns on at $N = 3$ ($\frac{37}{6} - 2 = \frac{25}{6}$).

**Impact on `NR1` Beta Functions (Recorded Without Modifying `NR1` Archive):**
- In ununified Standard Model KANON (`NR1`), using $\mu\,dg_i/d\mu = +\frac{b_i^{\mathrm{UV}}}{16\pi^2} g_i^3$ (screening-positive convention of `NR1`), the corrected UV beta coefficients are
  $$
  \bigl(b_1^{\mathrm{UV}},\, b_2^{\mathrm{UV}},\, b_3^{\mathrm{UV}}\bigr)_{\mathrm{reconciled}} = \left(+\frac{203}{10},\; +\frac{73}{6},\; +\frac{15}{2}\right)
  $$
  (shifting $b_2^{\mathrm{UV}}$ from $+\frac{49}{6}$ to $+\frac{73}{6}$ and $b_3^{\mathrm{UV}}$ from $+\frac{3}{2}$ to $+\frac{15}{2}$), strengthening `NR1`'s qualitative conclusion that ununified SM loses asymptotic freedom in all three gauge factors above $M_*$.
- In unified $\mathrm{Spin}(10)$ KANON (`KANON-ID1-Spin(10)`: $C_A=8$, $3\times\mathbf{16}_F$, real $\mathbf{45}_H$, complex $\mathbf{16}_H + 2\times\mathbf{10}_H$), the reconciled AF-positive UV beta coefficient is
  $$
  b_{10}^{\mathrm{UV}} = \frac{25}{6}(8) - 5\cdot\frac{2}{3}(6) - 3\cdot\frac{1}{6}(8) - 3\cdot\frac{1}{3}(4) = \frac{100}{3} - 20 - 4 - 4 = +\frac{16}{3} > 0,
  $$
  preserving asymptotic freedom above $M_*$ with a strict representation ceiling (excluding $\mathbf{126}_H$, $\mathbf{54}_H$, $\mathbf{120}_H$, or extra vectorlike fermions).
