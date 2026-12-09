# A Symbol Calculus for Quadrature by Expansion: Stability of Two-Sided QBX on Smooth Boundaries

**Erli Wind-Andersen**

Icahn School of Medicine at Mount Sinai

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Python: 3.11–3.13](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-blue.svg)](https://www.python.org/)
[![checks](https://github.com/circlespie/qbx-symbol-calculus/actions/workflows/checks.yml/badge.svg)](https://github.com/circlespie/qbx-symbol-calculus/actions/workflows/checks.yml)
[![arXiv:2612.00652](https://img.shields.io/badge/arXiv-2612.00652-b31b1b.svg)](https://arxiv.org/abs/2612.00652)

## Summary

For the Laplace double layer, averaging the two QBX traces and restoring the
jump exactly cancels the leading filtering defect. On compact, closed $C^4$
curves and surfaces in two and three dimensions, with exactly integrated
expansion coefficients, the paper proves operator-norm convergence and
identifies its sharp curvature constant $B$. For expansion order
$p\ge2$, the defect norm is $rB+O(r^{5/3})$. In contrast, the one-sided trace
defect tends to $1/2$ in operator norm, so it does not converge to zero. On
analytic planar curves, the paper additionally proves order-$(p+1)$ convergence
of the exact-coefficient Nyström discretization.

This companion follows the frozen 27-page paper dated October 28, 2026,
source revision `fa106081488b1dc4ae7e15b2fe61788a2c8ca9e4`.

## Quick start

With Python 3.11–3.13 and TeX installed:

```sh
python -m pip install -r requirements.txt
python run_light.py
```

`make all` and `make light` run the same command. It uses one BLAS thread,
verifies stored-output hashes, evaluates exact formulas and symbolic identities,
checks quoted values against stored summaries, and builds all eight figures in
`figures/out/`. Measured values and runtime are written to `LIGHT_REPORT.json`.
The stored reference run passed in 47.50 seconds; see
[checks/REFERENCE_LIGHT_REPORT.json](checks/REFERENCE_LIGHT_REPORT.json).

Local figure builds require TeX Live with `pdflatex`, `standalone`, TikZ,
Computer Modern, `type1cm` and `type1ec`. On Debian/Ubuntu, install:

```sh
sudo apt-get install --no-install-recommends texlive-latex-extra texlive-pictures cm-super
```

CI mirrors the alias-geometry companion: Python 3.11, 3.12 and 3.13, binary
Python dependencies, and all claim checks **without figure builds**. It runs
`make test`, equivalent to `python run_light.py --skip-figures`, so CI does not
require TeX. The default local command includes figures. Neither mode starts
heavy computations. Numerical checks do not prove general theorems; symbolic
checks use the representative orders stated in the code. Floating-point results
and PDF bytes can vary across platforms and dependency versions.

## Paper map

The paper has eight figures and no numbered tables. Source filenames retain
their original identifiers; the paper numbers below are authoritative. Output
PDF names are relative to `figures/out/`. All inexpensive checks are in
`checks/check_claims.py` and run through `run_light.py`. Every stored output in
`data/` has a SHA256 entry in `data/SHA256SUMS`.

| Paper location / claim | Script or source | Expected value / output | Cost |
|---|---|---|---|
| Figure 1, normal-row geometry | `sections/section02/geometry.tex` | `F1_qbx_geometry.pdf`; TikZ schematic, no numerical script | Light |
| Figure 2, Poisson filters and equispaced hedgehog | `sections/section02/F2_flat_world.py`; `checks/check_claims.py` | p = 2, 4, 8, 16; half-heights near p + 2/3; order 8: hedgehog 2.6, QBX 8.7; `F2_flat_world.pdf` | Light |
| Section 3, circle/sphere exact filters and sphere limit | `checks/check_claims.py` | Direct finite sums equal binomial/negative-binomial CDFs; sphere scaled defect tends to the displayed coefficient; nonzero circle modes in [-3/4, -1/4], constant mode -1 | Light |
| Figure 3, curvature mechanism | `sections/section04/curvature_mechanism.tex` | `F3_curvature_mechanism.pdf`; TikZ schematic, no numerical script | Light |
| Section 4, b1 identities; Lemma 5.4 low-frequency coefficient | `checks/check_claims.py` | Sphere/circle limits, two d = 3 Fourier transforms, Taylor-row identity, and low-frequency coefficient pass | Light |
| Figure 4, spheroid curvature map | `sections/section04/F6_spheroid_map.py` | p = 8, c = 2: B about 0.14 at poles; `F6_spheroid_map.pdf` | Light |
| Theorem 5.1, Lemmas 5.3-5.4, Corollaries 5.6-5.8, Remark 5.9 | `checks/check_claims.py`; Section 7 block computations below | Formula checks and finite-dimensional illustrations only; proofs and hypotheses are in the paper | Light checks / heavy illustrations |
| Theorem 6.1, analytic-curve convergence | `sections/section06/curved_theorem.py` | Full refinement experiment and admissibility checks; proof is in Appendix A | Heavy |
| Section 6, branch distance and pre-asymptotic law | `sections/section06/branch_geometry.py`; `checks/check_claims.py` | delta = 0.0419 (rounded); maximum observed-order discrepancy < 0.08, from stored admissible refinement pairs | Light; original solves heavy |
| Figure 5, circle/kite spectra | `sections/section07/kite/compute.py`; `sections/section07/kite/F4_spectra.py` | N = 512, p = 6, nu = 3, oversampling 8; imaginary parts < 1.2e-5; `F4_spectra.pdf` | Heavy assembly / light rendering |
| Figure 6, GMRES | `sections/section07/kite/compute.py`; `sections/section07/discrete/compute.py`; `sections/section07/F11_gmres.py` | Kite one/two: 179/11 at 1e-13; spheroid smooth 8/8 and source 217/10 at 1e-10; `F11_gmres.pdf` | Heavy solves / light rendering |
| Figure 7(a), selected block norms | `sections/section07/blocks/reproduce.sh`; `sections/section07/F7_prediction_measurement.py` | Ratios 0.945–0.990 at r = 0.04, 0.08; extrapolations 0.994–0.999 | Heavy / stored outputs |
| Figure 7(b), spheroid row symbols | `sections/section07/rows/sweep.py`, `sections/section07/rows/analyze.py`; `sections/section07/F7_prediction_measurement.py` | Maxima within about 1.5%; bounded remainder/r^2 on sampled band; `F7_prediction_measurement.pdf` | Heavy sweep / light checks and rendering |
| Figure 8 and Section 7, discrete spectra | `sections/section07/discrete/compute.py`; `sections/section07/F12_discrete_spectra.py` | p = 4: sigma_min 2.435e-4 vs 0.4831, condition 4118 vs 2.08; p = 8 one-sided sigma_min 0.017; sphere error < 1.32e-11; `F12_discrete_spectra.pdf` | Heavy / stored outputs |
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
  Dense reference solves reach N = 4096; allow tens of minutes or longer and
  several GB of memory. The paper's kite comparison is reproducible from
  this experiment, `branch_geometry.py`, and the formula in `check_claims.py`.
  Stored inputs are `data/curved_theorem.json`, `data/branch_points.json`,
  and `data/preasymptotic.json`.

Heavy output paths are separate from the shipped `data/` records. To refresh
plots after a heavy run, use `python3 refresh_data.py --help`; regeneration
is explicit and never silently replaces the shipped records.

## Repository layout

```text
.github/   GitHub Actions checks on three Python versions
checks/    Claim checks and the preserved reference-run report
data/      Small stored numerical outputs, provenance and SHA256 hashes
figures/   Generated figures in out/ (created by the local run)
sections/  Figure sources and computations organized by paper section
src/       Shared numerical and plotting code
```

## Scope and provenance

The continuous operator results use exact expansion coefficients. Surface
computations use finite modal spaces with coefficient quadrature. A selected
block norm is a lower bound on the full operator norm. Two radii do not establish
an asymptotic rate. The pre-asymptotic law is a prediction, not a proved estimate.
[CLAIMS.md](CLAIMS.md) preserves these distinctions and quotes the paper's
statements. The general Helmholtz operator theorem and fully discrete
three-dimensional convergence remain open.

[data/PROVENANCE.json](data/PROVENANCE.json) records source checksums and
extraction operations. Figure 8 uses singular values extracted from the original
modal matrices; rendering requires no matrix assembly or heavy factorization.
Figures 1 and 3 are original TikZ schematics, with no numerical scripts.

## Citation

Use [CITATION.cff](CITATION.cff) to cite the paper and this companion, or use
the BibTeX entry below:

```bibtex
@misc{windandersen2026qbx,
  author        = {Erli Wind-Andersen},
  title         = {A Symbol Calculus for Quadrature by Expansion: Stability of Two-Sided QBX on Smooth Boundaries},
  year          = {2026},
  eprint        = {2612.00652},
  archivePrefix = {arXiv},
  primaryClass  = {math.NA},
  url           = {https://arxiv.org/abs/2612.00652}
}
```

Preprint: https://arxiv.org/abs/2612.00652.
Repository: https://github.com/circlespie/qbx-symbol-calculus.

## License

Code is available under the [MIT License](LICENSE).
