
---

### 2. Code complet de `tests/test_vulcain.py`
Remplacez tout le contenu de **`tests/test_vulcain.py`** par ce code :

```python
import sys
import os
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src")))

from vulcain_v5_complete import (
    build_l1_wheel,
    isolate_ntt_moduli,
    ntt_cyclic_mul,
    solve_vulcain_v5_1,
)

def test_l1_primorial_wheel():
    residues, gaps = build_l1_wheel()
    assert len(residues) == 480
    assert sum(gaps) == 2310
    for i in range(240):
        assert residues[i] + residues[479 - i] == 2310

def test_ntt_cyclic_multiplication():
    moduli = isolate_ntt_moduli(two_adicity=8, num_moduli=1)
    q, omega = moduli[0]
    a = [i % q for i in range(16)]
    b = [(3 * i + 5) % q for i in range(16)]
    omega_16 = pow(omega, 256 // 16, q)
    c_ntt = ntt_cyclic_mul(a, b, q, omega_16)
    c_ref = [0] * 16
    for i in range(16):
        for j in range(16):
            c_ref[(i + j) % 16] = (c_ref[(i + j) % 16] + a[i] * b[j]) % q
    assert c_ntt == c_ref

def test_wilkinson_w12():
    w12 = np.poly(np.arange(1, 13, dtype=float))
    roots, back_err, certs = solve_vulcain_v5_1(w12)
    assert back_err < 1e-13
    assert all(c["certified"] for c in certs)

def test_chebyshev_t16():
    roots_cheb = np.cos(np.pi * (2 * np.arange(1, 17) - 1) / 32.0) + 0.1
    cheb_coeffs = np.poly(roots_cheb)
    roots, back_err, certs = solve_vulcain_v5_1(cheb_coeffs)
    assert back_err < 1e-13
    assert len(roots) == 16

if __name__ == "__main__":
    test_l1_primorial_wheel()
    test_ntt_cyclic_multiplication()
    test_wilkinson_w12()
    test_chebyshev_t16()
    print("ALL JORS UNIT TESTS PASSED
