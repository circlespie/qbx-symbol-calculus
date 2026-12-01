# QBX symbol calculus

Companion to *A Symbol Calculus for Quadrature by Expansion: Stability of
Two-Sided QBX on Smooth Boundaries*, Erli Wind-Andersen, Icahn School of
Medicine at Mount Sinai. This companion follows the frozen 27-page paper,
dated October 28, 2026, source revision
`fa106081488b1dc4ae7e15b2fe61788a2c8ca9e4`.

## Quick start

Python 3.11 or newer and TeX Live with `pdflatex`, `standalone`, TikZ,
Computer Modern fonts, `type1cm`, and `type1ec` are required for figure rendering.

```sh
python3 -m pip install -r requirements.txt
python3 run_light.py
```

`make light` is equivalent. The command uses one BLAS thread, checks stored
output hashes, evaluates exact formulas and symbolic identities, checks the
quoted values against stored numerical summaries, and builds eight figures in
`figures/out/`. It writes measured values and runtime to `LIGHT_REPORT.json`.
The reference run passed in 47.50 seconds and generated all eight figures;
see `checks/REFERENCE_LIGHT_REPORT.json`.
It never starts the heavy computations below. Numerical checks do not prove
general theorems; symbolic checks use the representative orders stated in the code.
Floating-point and PDF byte output can vary with platform and dependency versions.

## Paper map

The paper has eight figures and no numbered tables. Source filenames retain
their original figure identifiers; the paper numbers below are authoritative.
All inexpensive checks are in `checks/check_claims.py` and run through
`run_light.py`. Every output in `data/` has a SHA256 entry in `data/SHA256SUMS`.

| Paper location / claim | Computation or figure source | Expected value / output | Cost |
|---|---|---|---|
| Figure 1, normal-row geometry | `sections/section02/geometry.tex` | `figures/out/F1_qbx_geometry.pdf`; TikZ schematic, no numerical script | Light |
| Figure 2, Poisson filters and equispaced hedgehog | `sections/section02/F2_flat_world.py`; `checks/check_claims.py` | p=2,4,8,16; half-heights near p+2/3; order 8: hedgehog 2.6, QBX 8.7; `F2_flat_world.pdf` | Light |
| Section 3, circle/sphere exact filters and sphere limit | `checks/check_claims.py` | Direct finite sums equal binomial/negative-binomial CDFs; sphere scaled defect tends to the displayed coefficient; nonzero circle modes in [-3/4,-1/4], constant mode -1 | Light |
| Section 4, b1 identities; Lemma 5.4 low-frequency coefficient | `checks/check_claims.py` | Sphere/circle limits, two d=3 Fourier transforms, Taylor-row identity, and low-frequency coefficient pass | Light |
| Figure 3, curvature mechanism | `sections/section04/curvature_mechanism.tex` | `figures/out/F3_curvature_mechanism.pdf`; TikZ schematic, no numerical script | Light |
| Figure 4, spheroid curvature map | `sections/section04/F6_spheroid_map.py` | p=8, c=2: B about 0.14 at poles; `F6_spheroid_map.pdf` | Light |
| Theorem 5.1, Lemmas 5.3-5.4, Corollaries 5.6-5.8, Remark 5.9 | `checks/check_claims.py`; Section 7 block computations below | Formula checks and finite-dimensional illustrations only; proofs and hypotheses are in the paper | Light checks / heavy illustrations |
| Theorem 6.1, analytic-curve convergence | `sections/section06/curved_theorem.py` | Full refinement experiment and admissibility checks; proof is in Appendix A | Heavy |
| Section 6, branch distance and pre-asymptotic law | `sections/section06/branch_geometry.py`; `checks/check_claims.py` | delta=0.0419 (rounded); maximum observed-order discrepancy <0.08, from stored admissible refinement pairs | Light; original solves heavy |
| Figure 5, circle/kite spectra | `sections/section07/kite/compute.py`; `sections/section07/kite/F4_spectra.py` | N=512, p=6, nu=3, oversampling 8; imaginary parts <1.2e-5; `F4_spectra.pdf` | Heavy assembly / light rendering |
| Figure 6, GMRES | `sections/section07/kite/compute.py`; `sections/section07/discrete/compute.py`; `sections/section07/F11_gmres.py` | Kite one/two: 179/11 at 1e-13; spheroid smooth 8/8 and source 217/10 at 1e-10; `F11_gmres.pdf` | Heavy solves / light rendering |
| Figure 7(b), spheroid row symbols | `sections/section07/rows/sweep.py`, `analyze.py`; `sections/section07/F7_prediction_measurement.py` | Maxima within about 1.5%; bounded remainder/r^2 on sampled band; `F7_prediction_measurement.pdf` | Heavy sweep / light checks and rendering |
| Figure 7(a), selected block norms | `sections/section07/blocks/reproduce.sh`; `sections/section07/F7_prediction_measurement.py` | Ratios 0.945-0.990 at r=.04,.08; extrapolations 0.994-0.999 | Heavy / stored outputs |
| Figure 8 and Section 7, discrete spectra | `sections/section07/discrete/compute.py`; `sections/section07/F12_discrete_spectra.py` | p=4: sigma_min 2.435e-4 vs .4831, condition 4118 vs 2.08; p=8 one-sided sigma_min .017; sphere error <1.32e-11; `F12_discrete_spectra.pdf` | Heavy / stored outputs |
| Section 8 | No computation claims a solution of these problems | Open questions listed in `CLAIMS.md` | Not applicable |

## Heavy computations

These commands are explicit opt-ins. They are not invoked by `run_light.py`.
Costs are approximate, machine-dependent, and include no promise of a fixed
runtime. Only small numerical summaries are shipped, not assembled matrices.

* **Figure 7(a), finite blocks:** `bash sections/section07/blocks/reproduce.sh`.
  Requires a C++17 compiler and MPFR/GMP development libraries. Recorded block
  times sum to about 18 CPU minutes (including supplemental checks); allow
  tens of minutes or longer on a laptop. The sweep reaches degree 600.
  Stored per-block JSON files are `data/block_*.json`. Aggregated norms and
  two-radius fits are in `data/F7_prediction_measurement.json`.
  The script creates its own `outputs/` and computes the original selected
  blocks. No degree-192 or larger block is run by the light entry point.
* **Figures 6 and 8, quadrature-built surface matrices:**
  `python3 sections/section07/discrete/compute.py`.
  Allow several minutes to tens of minutes for the full 12-configuration
  refinement and solve suite. Individual stored final-assembly timings sum
  to about two minutes, excluding coarse assemblies, refinement, and solves.
  Stored singular values and solve summaries are in
  `data/F12_discrete_spectra.json`, histories in `data/F11_gmres.json`, and
  validation maxima in `data/discrete_validation.json`.
* **Figure 7(b), exact prolate row sweep:** run `sweep.py --c 2 --stage capped`,
  `sweep.py --c 2 --stage supplement`, and both stages with `--c 1.25`,
  from `sections/section07/rows/`, then `python3 analyze.py`.
  Allow tens of minutes to hours for high-precision modes through degree 2400.
  The compact numerical record is `data/row_metrics.json` plus
  `data/direction_constants.json`; the plotted row curves are preserved in
  `data/F7_prediction_measurement.json`.
* **Figures 5 and 6, kite:** `python3 sections/section07/kite/compute.py`.
  Conservatively heavy: allow several minutes for dense coefficient assembly,
  eigenvalues and unrestarted GMRES. Stored spectra and histories are in
  `data/F4_spectra.json` and `data/F11_gmres.json`.
* **Section 6 convergence measurements:**
  `python3 sections/section06/curved_theorem.py`.
  Dense reference solves reach N=4096; allow tens of minutes or longer and
  several GB of memory. The paper's kite comparison is reproducible from
  this experiment, `branch_geometry.py`, and the formula in `check_claims.py`.
  Stored inputs are `data/curved_theorem.json`, `data/branch_points.json`,
  and `data/preasymptotic.json`.

Heavy output paths are separate from the shipped `data/` records. To refresh
plots after a heavy run, use `python3 refresh_data.py --help`; regeneration
is explicit and never silently replaces the shipped records.

## Scope and provenance

The continuous operator results use exact expansion coefficients. The surface
computations use finite modal spaces with coefficient quadrature. A selected
block norm is a lower bound on the full operator norm. Two radii do not establish
an asymptotic rate. The pre-asymptotic law is a prediction, not a proved estimate.
`CLAIMS.md` preserves these distinctions and quotes the paper's statements.

`data/PROVENANCE.json` records source checksums and extraction operations.
Figure 8 stores singular values extracted from the original modal matrices,
so figure rendering requires no matrix assembly or heavy factorization.
The geometry schematics are original TikZ sources. Code is licensed under MIT.
See `CITATION.cff`; the arXiv identifier remains a placeholder until assigned.

Repository: https://github.com/circlespie/qbx-symbol-calculus
