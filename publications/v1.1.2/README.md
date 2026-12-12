# KANON — Papers I and II corrected publication release candidate

Proposed release version: v1.1.2 (Paper I REV5, Paper II REV6). Parent source: immutable v1.1.1, commit ad413c6eaaccb44464fe5e1774a74eb2b2c1e3b4. Paper III remains the historical v1.1.1 manuscript; no claim of corrected Paper III/MCMC completion.

## Scientific status

Paper I: corrected transverse Euclidean Yang–Mills Hessian and added a scoped flat-Cartan gravity–gauge Schur cancellation; H1–H5, O1, O2 and arbitrary curved-background obligations remain as in the manuscript.

Paper II: exact Jordan matter-only coefficients C0=9531367/200, C1=-6739/8; corrected rational square-free pole-mass terminology, Planck-mass and sphaleron assumptions. Original source was authenticated against v1.1.1. Recovered Stage 6 solver from Google Drive archive CKPT05_RC8_ID1_PRIMORDIAL_AND_COSMOLOGY_BRIDGE.tar.gz (id 19TVamLEebmdPj6dARlpcaELIfmjl0tvy, dated 7 December 2026). The original callable source SHA256 is 82b10e4116e6021def26ad66d9fb6659a24852b436e381251794ef30a77ccd50. 13 nonlinear integrations including nine corrected matching-scale values reproduce archived central spectra/reheating and old scale band. Corrected sampled maximum absolute fractional As variation 0.006373143023086031 (0.6373143023%); endpoint shifts [-0.631643227%,+0.637314302%]. The historical 0.6% threshold fails; explicitly recorded, not silently changed. Tighter tolerances and fourfold field-map refinement change the endpoint band by 1.544266659e-10. No microscopic calibration parameters retuned; no new seven-dataset likelihood run. The recovered solver varies delta_1 only, not a separate off-central C0 term. Results are scoped to that prescription, not a complete finite-threshold uncertainty budget.

## Reproduction

Use Python 3, NumPy and SciPy. From the unpacked package run:

```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u replay/run_scale_band.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u replay/run_precision_audit.py
```

The original solver is copied unchanged. The precision script writes its own derived source with only recorded numerical-control changes. The manuscripts' self-contained ZIPs include LaTeX source, bibliography and BBL. Compile in clean directories using pdflatex three times; a separate BibTeX pass is not necessary for the supplied BBL. PDFs were compiled and the amended page rendered and inspected. No peer review or journal submission is claimed. Release metadata and DOI must be verified after publication, not anticipated.
