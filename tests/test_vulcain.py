import sys
import os
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src")))

from vulcain_v5_complete import (
    build_l1_wheel,
    isolate_ntt_moduli,
    ntt_cyclic_mul,
    mbc_annealing_v5,
    certify_blocks_smale,
    aberth_ehrlich_fast_refinement,
)

def _solve_poly(P_coeffs):
    P_arr = np.asarray(P_coeffs, dtype=float)
    P_arr = P_arr / P_arr[0]
    blocks, _, _, is_odd = mbc_annealing_v5(P_arr)
    P_even = np.append(P_arr, 0.0) if is_odd else P_arr
    certs = certify_blocks_smale(blocks, P_even)
    roots_init = []
    zero_removed = False
    for S, P in blocks:
        if is_odd and not zero_removed and abs(P) < 1e-10:
            roots_init.append(-S)
            zero_removed = True
            continue
        disc = S**2 - 4.0 * P
        sd = np.sqrt(abs(disc))
        if disc >= 0:
            roots_init.extend([(-S - sd) / 2.0, (-S + sd) / 2.0])
        else:
            roots_init.extend([complex(-S / 2.0, -sd / 2.0), complex(-S / 2.0, sd / 2.0)])
    roots_refined, final_err = aberth_ehrlich_fast_refinement(roots_init, P_arr)
    return roots_refined, final_err, certs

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
    roots, back_err, certs = _solve_poly(w12)
    assert back_err < 1e-13
    assert all(c["certified"] for c in certs)

def test_chebyshev_t16():
    # Polynôme de Chebyshev décalé T_16(x - 0.1) unitaire
    roots_cheb = np.cos(np.pi * (2 * np.arange(1, 17) - 1) / 32.0) + 0.1
    cheb_coeffs = np.poly(roots_cheb)
    roots, back_err, certs = _solve_poly(cheb_coeffs)
    assert back_err < 1e-13
    assert len(roots) == 16


if __name__ == "__main__":
    test_l1_primorial_wheel()
    test_ntt_cyclic_multiplication()
    test_wilkinson_w12()
    test_chebyshev_t16()
    print("ALL JORS UNIT TESTS PASSED SUCCESSFULLY.")
