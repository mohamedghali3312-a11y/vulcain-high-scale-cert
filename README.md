# VulcainHighScaleCert

[![DOI](https://zenodo.org)](https://doi.org)
[![Verify Unified High-Scale C99, Python & Lean 4 Pipeline](https://github.com)](https://github.com)
[![License: MIT](https://shields.io)](LICENSE)

**High-Precision Numerical Evidence & Conditional Lean 4 Certificate Checking for Number Theory, Polynomial Factorization, and Post-Quantum Cryptography**

## Scope & Scientific Framing

This repository provides **reproducible numerical evidence and machine-checked conditional certificates**—not an unconditional analytic proof of the Riemann Hypothesis. High-precision bounds are computed in C99/OpenMP (using IEEE-754 hardware-directed rounding and 106-bit double-double error-free transformations) and exported as standalone **Lean 4** theorems verified via `lake build`, alongside static algebraic and monotonicity lemmas (`SpectralTailProof.lean`).

## Components & Lean 4 Certificates Verified by CI

1. **Static Algebraic & Monotonicity Lemmas (`SpectralTailProof.lean`):** Formally proves the primorial wheel mirror symmetry on $V_4 = 2310$, strict monotonicity of Hadamard spectral denominator weights ($1 + 4T^2 < 1 + 4\gamma^2$), and the integer equivalence of Robin's inequality criterion.
2. **Jensen Polynomials (`src/jensen_deg64_openmp.c` $\rightarrow$ `JensenDeg64Cert.lean`):** Computes roots of the degree-64 Jensen polynomial $J_{64,0}(x)$ in 106-bit double-double arithmetic and certifies disjoint real root isolation disks.
3. **Robin's Inequality at Ultra-High Scales (`src/robin_ultra_scale_1e14.c` $\rightarrow$ `RobinUltra1e14Cert.lean`):** Evaluates smoothed Riemann-Weil explicit bounds over 80 verified zeros using directed rounding (`<fenv.h>`) to check $\delta(N) < 0$ across 20 macro-scales up to $N \approx 10^{1.02 \times 10^{14}}$, conditional on Büthe–Dusart analytic bounds.
4. **Post-Quantum Cryptography ML-KEM-768 (`src/mlkem768_poly_mul_certified.c` $\rightarrow$ `MlKem768MulCert.lean`):** Implements division-free Montgomery/Barrett NTT multiplication in $\mathbb{Z}_{3329}[X]/(X^{256}+1)$ (NIST FIPS 203), cross-validates against schoolbook negacyclic multiplication, and checks canonical modular bounds.
5. **Hybrid Polynomial Root-Finding (`src/vulcain_v5_complete.py`):** Implements the three-stage `VULCAIN v5.1` pipeline combining L1 primorial wheels, 106-bit Error-Free Transformations (EFT), Smale-Kantorovich $\alpha$-certification, and vectorized Aberth-Ehrlich refinement.

## Build & Reproduction

```bash
# 1. Run Python VULCAIN v5.1 polynomial solver & Smale certification
python3 src/vulcain_v5_complete.py

# 2. Compile and execute C99/OpenMP kernels to emit Lean 4 certificates
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/jensen_deg64_openmp.c -o jensen64 -lm && ./jensen64
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/mlkem768_poly_mul_certified.c -o mlkem768 -lm && ./mlkem768
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/robin_ultra_scale_1e14.c -o robin1e14 -lm && ./robin1e14

# 3. Verify static lemmas and all generated Lean 4 certificates
lake build
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
