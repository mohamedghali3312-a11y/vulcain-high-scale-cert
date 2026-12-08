# VulcainHighScaleCert

[![Verify Unified High-Scale C99 & Lean 4 Pipeline](https://github.com)](https://github.com)

**Self-Certifying C99/OpenMP Kernels & Zero-Axiom Lean 4 Formal Verification Pipeline**  
Author: **Mohamed Ghali** (ORCID: `0009-0006-3364-5341`)

## Verified Benchmark Results (GitHub Actions CI — 4 OpenMP Threads)

All four kernels compile with `-O3 -fopenmp -frounding-math`, execute in **< 35 ms total**, and emit standalone Lean 4 (`v4.14.0`) proof certificates verified with **zero external axioms** (`0 sorryAx`):

| Benchmark / Kernel | Scale / Degree | Execution Time | Certified Bound / Throughput | Lean 4 Certificate |
| :--- | :--- | :--- | :--- | :--- |
| **Jensen Polynomial $J_{64,0}(x)$** | $d = 64$ (106-bit DD) | `5.20 ms` | All 64 roots disjoint & real | `JensenDeg64Cert.lean` |
| **Jensen Polynomial $J_{128,0}(x)$** | $d = 128$ (106-bit DD) | `2.30 ms` | All 128 roots disjoint & real | `BenchmarkCert.lean` |
| **ML-KEM-768 (NIST FIPS 203)** | $3 \times 3$ matrix-vec / $X^{256}+1$ | `4.63 µs` / op | **`215,783 ops/s`** (`70,594 poly-mul/s`) | `MlKem768MulCert.lean` |
| **Robin Spectral Bridge (80 Zeros)** | Up to $N \approx 10^{1.03 \times 10^{14}}$ | `0.123 ms` | $\delta_{\text{up}} \le -6.043 \times 10^{-8} < 0$ ($103{,}022$B digits) | `RobinUltra1e14Cert.lean` |
