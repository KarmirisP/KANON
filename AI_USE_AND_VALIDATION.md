# Generative Artificial Intelligence Use and Validation Protocol

**Project:** KANON — Factored Decic Gravity and a Coupled Higher-Derivative Quantum Gravity–Matter Framework (Papers I, II & III)  
**Author:** Panagiotis Karmiris (Independent Researcher, Greece)  
**Policy Reference:** IOP Publishing Generative AI Tools Policy (`https://publishingsupport.iopscience.iop.org/questions/generative-ai-tools/`)  
**Associated Reproducibility Archives:** `v1.1.0` (Papers I–III, Version DOI [`10.5281/zenodo.24972188`](https://doi.org/10.5281/zenodo.24972188), Concept DOI [`10.5281/zenodo.24968102`](https://doi.org/10.5281/zenodo.24968102)); historical `v1.0.0` (Papers I & II only, Version DOI [`10.5281/zenodo.24968103`](https://doi.org/10.5281/zenodo.24968103)); GitHub [`https://github.com/KarmirisP/KANON`](https://github.com/KarmirisP/KANON).

---

## 1. Tools and Model Provenance

During the research program and manuscript preparation for KANON Papers I and II, the author used generative artificial intelligence systems from two providers:

- **OpenAI:** ChatGPT and associated reasoning and coding models.
- **Google:** Gemini and associated reasoning and coding models (including Antigravity CLI/IDE agentic software-engineering workflows).

**Model-Version Transparency Note:** Because research exploration, symbolic algebra scripting, numerical auditing, and drafting occurred iteratively across evolving hosted model deployments whose exact internal vendor snapshot identifiers were not logged inside the historical computational tarballs, specific unlogged snapshot version strings are **not** retroactively guessed or fabricated here. The author retains final confirmation responsibility and may attach specific provider session/model snapshot identifiers if requested during journal peer review.

Artificial intelligence systems are **not** listed as authors. The author directed all research questions, critically evaluated all outputs, and accepts full responsibility for the scientific claims, mathematical derivations, interpretations, originality, and integrity of both manuscripts.

---

## 2. Substantive AI-Assisted Research Activities

### Paper I (Mathematical Foundations)
AI tools assisted with:
- Mathematical exploration, candidate proof structuring, and literature boundary mapping.
- Symbolic derivation drafting and executable `SymPy`/`mpmath` verification-script implementation (`companion/verify_kanon_foundations_all.py` and the portable `reproduce/02_recompute_paper1_symbolic.py`).
- Screening for algebraic inconsistencies, sign/normalization discrepancies, and counterexample construction (e.g., the three-prescription $M_2 = 2M_1$ obstruction, the rank-5 native scalaron RG tangent obstruction, and the full-block vs. isolated Schur distinction).
- Manuscript structuring, LaTeX typesetting, bibliography verification, and editing.

### Paper II (`KANON-ID1-S135-Z2-EQ` Realization and Cosmology)
AI tools assisted with:
- Theoretical model exploration and candidate microscopic realization screening.
- Symbolic and numerical algorithm design, scientific Python implementation, debugging, and parameter-matching scripts (`reproduce/03_recompute_paper2_microscopic.py`).
- Reproducible `CLASS`/`Cobaya` cosmological workflow engineering (`reproduce/04_reproduce_cosmology_likelihood.py`) and source-code/JSON integrity auditing.
- Cross-checking intermediate calculations, manuscript drafting, bibliography verification, and editing.

---

## 3. Strict Epistemic Separation of Verification Layers

To prevent circular validation, KANON enforces a strict four-way distinction among review and verification layers:

| Layer | Definition | Epistemic Role in KANON |
| :--- | :--- | :--- |
| **1. Human Author Review** | Direction of research objectives, physical/mathematical judgment, critical audit of derivations and limitations, and final scientific responsibility by Panagiotis Karmiris. | Authoritative ownership and final sign-off; **not** a substitute for formal peer review. |
| **2. Deterministic Verification** | Executable, repository-relative symbolic (`SymPy`), arbitrary-precision (`mpmath`), numerical ODE/BVP, and cosmological (`CLASS`/`Cobaya`) programs verified via SHA-256 checksums, zero-residual assertions, convergence tests, and negative controls (`reproduce/01`–`04`). | Establishes exact algebraic/numerical reproducibility of the coded equations under documented assumptions. |
| **3. Independent Numerical / Audit Implementations** | Standalone scripts written separately from the primary pipeline (e.g., the recovered standalone foundations tarballs `U34`–`U48`, the independent Stage A source-consistency audit `check_eq.py`/`threshold_bvp.py`, and direct geodesic differentiation cross-checking analytical Hessians). | Detects implementation bugs, normalization mismatches, and hidden circularities. |
| **4. AI-Assisted Cross-Checking** | Using reasoning/coding models (including cross-checking across OpenAI and Google systems) to hunt for sign errors, missing factors, dimensional inconsistencies, or edge cases. | Strictly a **heuristic bug-finding aid**. **Agreement between AI models is NEVER equated with mathematical proof, physical truth, or independent peer review.** |

---

## 4. Explicit Verification Boundaries and Unverified Obligations

The following epistemic boundaries are strictly enforced across both manuscripts and `CLAIM_TO_EVIDENCE_LEDGER.json`:

1. **Open Mathematical Obligations Are NOT Claimed Verified:** Paper I obligations **B1**, **B2-4**, **Q1**, **Q2**, **Q3**, the exhaustive **UVC4** essential BV quotient, and **UVC6** remain explicitly **open** or **conditional/open**. Neither AI assistance nor symbolic companions close these theorems.
2. **Conditional Benchmark Status of Paper II:** `KANON-ID1-S135-Z2-EQ` is explicitly a **conditional matched perturbative benchmark**, subject to limitations **L1**–**L8**. Calibrated / target-informed inputs ($\delta_M$, $m_\chi$, $M_\phi$, $b_y$, $m_0^2$, and the BVP-matched color-triplet threshold $M_T$) are never presented as blind predictions.
3. **Partial vs. Full Historical Reproduction:** `REPRODUCIBILITY.md` and `authorities/historical_authorities/UNAVAILABLE_AUTHORITIES.md` explicitly distinguish calculations independently recomputed from scratch in Tiers 1–4 from authenticated historical artifacts and unrecovered historical packages (`U45S`, `RC8_RENORMALIZED_REFERENCE_V1`). We never claim that every historical calculation was independently re-derived where evidence supports only partial reproduction.
4. **Bibliography Verification:** All bibliography references in Paper I (Rev. 2) and Paper II (Rev. 3) were programmatically audited against Crossref and arXiv metadata (correcting a title/identifier mismatch on an Anselmi citation in Paper I and an arXiv ID typo on Bhupal Dev et al. 2014 in Paper II, and updating DESI DR2 to its published *Phys. Rev. D* reference).

---

### Paper III (`KANON-CB80` Charge-Balanced Asymmetric SIDM Extension)
AI tools assisted with:
- Dark-sector gauge/discrete-symmetry exploration ($\mathrm{U}(1)_D \times \mathbb{Z}_{10} \times \mathbb{Z}_2^{\mathrm{ex}}$) and anomaly verification.
- Radiative-loop cross-validation (`CB6C` factor-of-2 optical-theorem reconciliation, covariant basis repair, and bounded `CB7` dark-scale scan).
- Coupled two-component gravothermal fluid solver engineering (`CB6D`), dense Numerov scattering transport caching, and `N = 56/112/224` convergence testing.
- Native `CLASS v3.2.3` ETHOS and `Cobaya 3.5.7` cosmological workflow engineering, external VizieR/arXiv catalog parsing, deduplication, locked pre-registration (`PAPER3_PREREGISTRATION.json`), and manuscript drafting/editing.

All Paper III AI-assisted outputs were subjected to deterministic recomputation, independent `CB6` and `CB7` replay audits, six native `CLASS` limit checks, negative controls, and locked pre-registered empirical criteria (`CONDITIONAL_EFT_WITH_MIXED_EMPIRICAL_RESULTS`).

---

## 5. Confirmed Author Declarations (All Three KANON Papers)

The author (Panagiotis Karmiris) has formally confirmed for KANON Papers I (Rev. 2), II (Rev. 3), and III (Rev. 1):
- **Funding:** This research received no external funding.
- **Competing Interests:** The author declares no competing financial or non-financial interests.
- **Generative AI Disclosures:** The verbatim **Declaration of Generative Artificial Intelligence Use** statements placed in the Acknowledgements of all three manuscripts accurately describe the tools used, the deterministic verification and limitation boundaries, and full sole-author responsibility.
