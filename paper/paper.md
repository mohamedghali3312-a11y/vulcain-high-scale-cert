---
title: 'VulcainHighScaleCert: High-Precision Numerical Evidence and Conditional Lean 4 Certificate Checking for Number Theory and Polynomial Factorization'
tags:
  - C99
  - Python
  - Lean 4
  - interval arithmetic
  - polynomial factorization
  - post-quantum cryptography
authors:
  - name: Mohamed Ghali
    orcid: 0009-0006-3364-5341
    affiliation: 1
affiliations:
  - name: Independent Researcher, France
    index: 1
date: 11 December 2026
bibliography: paper.bib
---

# Summary

`VulcainHighScaleCert` is an open-source computational framework combining high-performance C99/OpenMP numerical kernels, compensated floating-point arithmetic, and formal certificate verification in **Lean 4** [@moura2021]. Rather than claiming an unconditional formal proof of open analytic conjectures, the software provides reproducible numerical evidence paired with machine-checked conditional certificates (`lake build`):

1. **Static Algebraic & Monotonicity Proofs (`SpectralTailProof.lean`):** Formally verifies the mirror involution symmetry on the Level-1 primorial wheel $V_4 = 2310$, strict monotonicity of Hadamard spectral denominator weights, and scaled integer soundness for Robin's criterion.
2. **Certified Root Isolation for Jensen Polynomials:** Computes roots of the degree-64 Jensen polynomial $J_{64,0}(x)$ in 106-bit double-double arithmetic [@dekker1971] and exports disjoint real isolation disk bounds verified in Lean 4.
3. **Conditional Spectral Verification of Robin's Inequality:** Evaluates smoothed Riemann-Weil explicit bounds over non-trivial zeta zeros using hardware-directed IEEE-754 rounding (`<fenv.h>`) [@robin1984; @buthe2016] to certify $\delta(N) < 0$ across ultra-high macro-scales up to $N \approx 10^{1.02 \times 10^{14}}$ conditional on established analytic tail estimates.
4. **Post-Quantum Cryptography & Hybrid Polynomial Solving (`VULCAIN v5.1`):** Implements division-free Montgomery/Barrett Number Theoretic Transforms (NTT) for ML-KEM-768 (NIST FIPS 203) alongside a three-stage polynomial root-finding pipeline coupling Error-Free Transformations (EFT) [@ogita2005], Smale-Kantorovich $\alpha$-certification [@smale1986], and overflow-safe vectorized Aberth-Ehrlich refinement [@aberth1973; @bini1996].

# Statement of Need

Standard double-precision numerical libraries suffer from catastrophic cancellation on ill-conditioned polynomials (e.g., Wilkinson or Mignotte polynomials) and lack formal guarantees on inequality signs in computational number theory. `VulcainHighScaleCert` bridges high-speed parallel execution (C99/OpenMP and vectorized NumPy) with deterministic proof checking by combining static Lean 4 structural lemmas with automated translation of numerical interval enclosures into self-contained Lean 4 theorems.

# References
