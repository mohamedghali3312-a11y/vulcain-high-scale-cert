---
title: 'VulcainHighScaleCert: A Self-Certifying C99/OpenMP and Lean 4 Suite for Interval Root Isolation, Spectral Bounds, and Post-Quantum NTT'
tags:
  - C99
  - OpenMP
  - Lean 4
  - interval arithmetic
  - formal verification
  - post-quantum cryptography
authors:
  - name: Mohamed Ghali
    orcid: 0009-0006-3364-5341
    affiliation: 1
affiliations:
  - name: Independent Researcher, Bordeaux, France
    index: 1
date: 9 December 2026
bibliography: paper.bib
---

# Summary

`VulcainHighScaleCert` is a dependency-free, open-source computational suite written in portable C99 with OpenMP parallelization that bridges high-performance numerical kernels and machine-checked formal verification in **Lean 4** [@moura2021]. Rather than separating fast floating-point exploration from rigorous proof checking, each C99 module uses hardware-directed IEEE-754 interval arithmetic (`<fenv.h>`) or 106-bit Double-Double Error-Free Transformations (EFT) [@dekker1971] and automatically emits rational proof certificates verified by Lean 4's `norm_num` tactic (`0 sorryAx`).

# Statement of Need

High-throughput scientific computing and formal theorem proving typically operate in disconnected ecosystems. Conventional floating-point libraries (`double`) suffer from catastrophic cancellation on ill-conditioned polynomials, whereas symbolic computer algebra systems rely on heavy external dependencies (`GMP`, `FLINT`, `LAPACK`). Conversely, interactive theorem provers guarantee logical soundness but can be slow when evaluating large numerical grids directly inside the kernel.

`VulcainHighScaleCert` addresses this gap by combining self-contained, zero-dependency C99/OpenMP kernels with automated Lean 4 certificate generation across three benchmark domains:

1. **Certified Jensen Polynomial Hyperbolicity (`jensen_deg64_openmp.c` $\rightarrow$ `JensenDeg64Cert.lean`):** Computes the cumulants of the Riemann $\xi$-function in 80-bit extended precision, isolates all $64$ roots of $J_{64,0}(x)$ in parallel via 106-bit Double-Double Aberth–Ehrlich iterations [@aberth1973; @bini1996], and certifies pairwise-disjoint Smith–Aberth inclusion disks ($r_i + r_{i+1} < z_{i+1} - z_i$) in Lean 4, proving all $64$ roots are simple and real [@griffin2019].
2. **Ultra-Scale Spectral Bounds for Guy Robin's Inequality (`robin_ultra_scale_1e14.c` $\rightarrow$ `RobinUltra1e14Cert.lean` & `SpectralTailMonotonicity.lean`):** Evaluates the Riemann–Weil explicit formula across $20$ logarithmic scales up to $N \approx 10^{1.02 \times 10^{14}}$ using hardware-directed rounding (`FE_DOWNWARD`/`FE_UPWARD`) paired with a pure Lean 4 proof of strict antitonicity for the analytic tail envelope [@robin1984].
3. **Constant-Time Post-Quantum NTT (`mlkem768_poly_mul_certified.c` $\rightarrow$ `MlKem768MulCert.lean`):** Implements division-free, constant-time Montgomery and Barrett reductions for negacyclic polynomial multiplication in $\mathbb{F}_{3329}[X]/(X^{256}+1)$ following **NIST FIPS 203 (ML-KEM-768)** [@nist2024], cross-validated against schoolbook multiplication and formally checked in Lean 4.

# Verification and Reproducibility

All C99/OpenMP kernels compile cleanly under strict flags (`-std=c99 -Wall -Wextra -Werror -frounding-math`) and execute continuously via GitHub Actions, building and verifying all generated Lean 4 certificates against `Mathlib` without `sorryAx`. The release is permanently archived on Zenodo [@ghali2026].

# References
