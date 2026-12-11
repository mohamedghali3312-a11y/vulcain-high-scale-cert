import sys
import os
import numpy as np

# Ajouter le dossier src/ au chemin d'importation
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src")))

from vulcain_v5_complete import (
    build_l1_wheel,
    isolate_ntt_moduli,
    ntt_cyclic_mul,
    solve_vulcain_v5_1,
)

def test_l1_primorial_wheel():
    residues, gaps = build_l1_wheel()
    assert len(residues) == 480, "Euler totient phi(2310) must be 480"
    assert sum(gaps) == 2310, "Sum of wheel gaps must equal V4 = 2310"
    # Vérification de la symétrie miroir r <-> V4 - r
    for i in range(240):
        assert residues[i] + residues[479 - i] == 2310

def test_ntt_cyclic_multiplication():
    moduli = isolate_ntt_moduli(two_adicity=8, num_moduli=1)
    q, omega = moduli[0]
    a = [i % q for i in range(16)]
    b = [(3 * i + 5) % q for i in range(16)]
    # Convolution cyclique NTT vs calcul naïf
    omega_16 = pow(omega, 256 // 16, q)
    c_ntt = ntt_cyclic_mul(a, b, q, omega_16)
    c_ref = [0] * 16
    for i in range(16):
        for j in range(16):
            c_ref[(i + j) % 16] = (c_ref[(i + j) % 16] + a[i] * b[j]) % q
    assert c_ntt == c_ref, "NTT cyclic multiplication mismatch"

def test_wilkinson_w12():
    w12 = np.poly(np.arange(1, 13, dtype=float))
    roots, back_err, certs = solve_vulcain_v5_1(w12)
    assert back_err < 1e-13, f"Wilkinson W12 backward error too high: {back_err}"
    assert all(c["certified"] for c in certs), "All 6 quadratic blocks of W12 must pass Smale certification"

def test_chebyshev_t16():
    # Polynôme de Chebyshev T_16(x) unitaire
    cheb_coeffs = np.polynomial.chebyshev.cheb2poly([0]*16 + [1])[::-1]
    cheb_coeffs = cheb_coeffs / cheb_coeffs[0]
    roots, back_err, certs = solve_vulcain_v5_1(cheb_coeffs)
    assert back_err < 1e-13, f"Chebyshev T16 backward error too high: {back_err}"
    assert len(roots) == 16

if __name__ == "__main__":
    test_l1_primorial_wheel()
    test_ntt_cyclic_multiplication()
    test_wilkinson_w12()
    test_chebyshev_t16()
    print("ALL JORS UNIT TESTS PASSED SUCCESSFULLY.")
