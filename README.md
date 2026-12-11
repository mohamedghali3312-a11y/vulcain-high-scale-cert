# VulcainHighScaleCert

[![DOI](https://zenodo.org)](https://doi.org)
[![Verify Unified High-Scale C99, Python & Lean 4 Pipeline](https://github.com)](https://github.com)
[![License: MIT](https://shields.io)](LICENSE)

**Unified C99/OpenMP, Python & Lean 4 Formal Certification Pipeline for High-Scale Number Theory, Polynomial Factorization, and Post-Quantum Cryptography**

## Overview

`VulcainHighScaleCert` provides a reproducible two-stage computational certification framework combining high-performance numerical kernels (using IEEE-754 hardware-directed rounding and 106-bit double-double error-free transformations) with formal theorem verification in **Lean 4**:

1. **Jensen Polynomials (`src/jensen_deg64_openmp.c` → `JensenDeg64Cert.lean`):** Computes the roots of the degree-64 Jensen polynomial \(J_{64,0}(x)\) associated with the Riemann ξ-function in 106-bit double-double arithmetic and certifies disjoint real root isolation disks.
2. **Robin's Inequality at Ultra-High Scales (`src/robin_ultra_scale_1e14.c` → `RobinUltra1e14Cert.lean`):** Evaluates smoothed Riemann-Weil spectral bounds over 80 non-trivial zeros using hardware-directed rounding (`<fenv.h>`) to certify δ(N) < 0 across 20 macro-scales up to \(N \approx 10^{1.02 \times 10^{14}}\).
3. **Post-Quantum Cryptography ML-KEM-768 (`src/mlkem768_poly_mul_certified.c` → `MlKem768MulCert.lean`):** Implements division-free Montgomery/Barrett Number Theoretic Transforms (NTT) in \(\mathbb{Z}_{3329}[X]/(X^{256}+1)\) (NIST FIPS 203), cross-validates against schoolbook negacyclic multiplication, and formally certifies canonical modular bounds.
4. **Hybrid Polynomial Root-Finding & α-Certification (`src/vulcain_v5_complete.py`):** Implements the three-stage `VULCAIN v5.1` pipeline combining L1 primorial wheels (V₄ = 2310), 106-bit Error-Free Transformations (EFT), Smale-Kantorovich α-certification, and overflow-safe vectorized Aberth-Ehrlich refinement.

## Repository Structure

```text
vulcain-high-scale-cert/
├── .github/workflows/verify_all.yml   # Automated CI pipeline (Python, C99/OpenMP, Lean 4)
├── src/
│   ├── jensen_deg64_openmp.c          # Degree-64 Jensen polynomial double-double kernel
│   ├── mlkem768_poly_mul_certified.c  # NIST FIPS 203 ML-KEM-768 NTT & certificate generator
│   ├── robin_ultra_scale_1e14.c       # Directed-rounding spectral verifier for Robin's inequality
│   └── vulcain_v5_complete.py         # Three-stage polynomial solver & Smale certifier
├── lakefile.toml                      # Lean 4 build configuration
├── lean-toolchain                     # Lean 4 compiler version specification
├── paper.md                           # JOSS summary manuscript
├── paper.bib                          # BibTeX references
└── LICENSE                            # MIT License
```

## Requirements

* **C Compiler:** `gcc` or `clang` with C99, OpenMP (`-fopenmp`), and IEEE-754 rounding support (`-frounding-math`).
* **Python:** Python 3.10+ with `numpy`.
* **Formal Verifier:** Lean 4 (`elan` / `lake`, toolchain specified in `lean-toolchain`).

## Build & Reproduction

Run the Python benchmark and C99/OpenMP kernels to generate the Lean 4 certificates, then verify all theorems with `lake`:

```bash
# 1. Run Python VULCAIN v5.1 polynomial solver & Smale certification
python3 src/vulcain_v5_complete.py

# 2. Compile and execute C99/OpenMP kernels to emit Lean 4 certificates
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/jensen_deg64_openmp.c -o jensen64 -lm && ./jensen64
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/mlkem768_poly_mul_certified.c -o mlkem768 -lm && ./mlkem768
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/robin_ultra_scale_1e14.c -o robin1e14 -lm && ./robin1e14

# 3. Formally verify all generated Lean 4 certificates
lake build
```

## Citation

If you use this software in your research, please cite it using the Zenodo DOI:

```bibtex
@software{ghali_2026_vulcain,
  author       = {Ghali, Mohamed},
  title        = {{VulcainHighScaleCert: Unified C99/OpenMP, Python \& Lean 4 Certified Pipeline}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.1.0},
  doi          = {10.5281/zenodo.25082594},
  url          = {https://doi.org}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
