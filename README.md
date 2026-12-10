# VulcainHighScaleCert

**Unified C99/OpenMP & Lean 4 Formal Certification Pipeline for High-Scale Number Theory and Post-Quantum Cryptography**

## Overview

This repository provides a reproducible two-stage computational certification framework combining high-precision C99/OpenMP numerical kernels (using IEEE-754 directed rounding and double-double error-free transformations) with formal verification in **Lean 4**:

1. **Jensen Polynomials (`src/jensen_deg64_openmp.c` $\rightarrow$ `JensenDeg64Cert.lean`):** Computes the roots of the Jensen polynomial $J_{64,0}(x)$ associated with the Riemann $\xi$-function in 106-bit double-double arithmetic and certifies disjoint real root isolation disks.
2. **Robin's Inequality at Ultra-High Scales (`src/robin_ultra_scale_1e14.c` $\rightarrow$ `RobinUltra1e14Cert.lean`):** Evaluates smoothed Riemann-Weil spectral bounds over 80 non-trivial zeros using hardware-directed rounding (`<fenv.h>`) to certify $\delta(N) < 0$ across 20 macro-scales up to $N \approx 10^{1.02 \times 10^{14}}$.
3. **Post-Quantum Cryptography ML-KEM-768 (`src/mlkem768_poly_mul_certified.c` $\rightarrow$ `MlKem768MulCert.lean`):** Implements division-free Montgomery/Barrett NTT polynomial multiplication in $\mathbb{Z}_{3329}[X]/(X^{256}+1)$ (NIST FIPS 203), cross-validates against schoolbook negacyclic multiplication, and formally certifies canonical modular bounds.

## Requirements

* **C Compiler:** `gcc` or `clang` with C99, OpenMP (`-fopenmp`), and IEEE-754 rounding support (`-frounding-math`).
* **Formal Verifier:** Lean 4 (`elan` / `lake`, toolchain specified in `lean-toolchain`).

## Build & Reproduction

Run the C99/OpenMP kernels to generate the Lean 4 certificates, then verify all theorems with `lake`:

```bash
# 1. Compile and run C99 kernels
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/jensen_deg64_openmp.c -o jensen64 -lm && ./jensen64
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/mlkem768_poly_mul_certified.c -o mlkem768 -lm && ./mlkem768
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/robin_ultra_scale_1e14.c -o robin1e14 -lm && ./robin1e14

# 2. Verify all generated Lean 4 certificates
lake build
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
