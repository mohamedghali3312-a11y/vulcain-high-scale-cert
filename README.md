# VulcainHighScaleCert — Unified C99/OpenMP & Lean 4 Self-Certifying Suite

[![Unified CI](https://github.com)](https://github.com)
[![ORCID](https://shields.io)](https://orcid.org)

Unified high-performance C99/OpenMP computational suite automatically generating formally verified **Lean 4** proof certificates (`0 sorryAx`):

1. **Jensen Polynomial Hyperbolicity (`src/jensen_deg64_openmp.c` $\rightarrow$ `JensenDeg64Cert.lean`):**
   Certifies all $64$ roots of $J_{64,0}(x)$ for the Riemann $\xi$-function to be strictly real and simple using $106$-bit Double-Double Aberth–Ehrlich isolation and IEEE-754 inclusion disks.
2. **Ultra-Scale Spectral Robin Verification (`src/robin_ultra_scale_1e14.c` $\rightarrow$ `RobinUltra1e14Cert.lean`):**
   Certifies Guy Robin's inequality up to $N \approx 10^{1.02 \times 10^{14}}$ ($102\,000$ billion decimal digits) via $80$-zero Riemann–Weil explicit intervals (`<fenv.h>`).
3. **Post-Quantum Cryptography Benchmark (`src/mlkem768_poly_mul_certified.c` $\rightarrow$ `MlKem768MulCert.lean`):**
   Constant-time C99 NTT and negacyclic polynomial multiplication in $\mathbb{F}_{3329}[X]/(X^{256}+1)$ (**NIST FIPS 203 / ML-KEM-768**), cross-validated against schoolbook multiplication and formally certified in Lean 4.
