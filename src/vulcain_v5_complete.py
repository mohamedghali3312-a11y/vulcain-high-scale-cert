import math
import numpy as np

V4 = 2310
W_5_12 = 13 * 17 * 19 * 23 * 29 * 31 * 37
_SPLIT = 134217729.0

def build_l1_wheel():
    half = [r for r in range(1, V4 // 2, 2) if math.gcd(r, V4) == 1]
    residues = half + [V4 - r for r in reversed(half)]
    gaps = [(residues[(i + 1) % 480] - residues[i]) % V4 for i in range(480)]
    return residues, gaps

def isolate_ntt_moduli(two_adicity=8, num_moduli=2):
    residues, _ = build_l1_wheel()
    res_set, moduli = set(residues), []
    K = (1 << (30 - two_adicity)) + 1
    while len(moduli) < num_moduli:
        q = (K << two_adicity) + 1
        if (q % V4) in res_set and math.gcd(q, W_5_12) == 1:
            for a in range(2, 50):
                if pow(a, (q - 1) // 2, q) == q - 1:
                    omega = pow(a, (q - 1) // (1 << two_adicity), q)
                    moduli.append((q, omega))
                    break
        K += 1
    return moduli

def ntt_cyclic_mul(a, b, q, omega):
    n = len(a)
    def _ntt(vec, root):
        res = list(vec)
        j = 0
        for i in range(1, n):
            bit = n >> 1
            while j & bit:
                j ^= bit
                bit >>= 1
            j ^= bit
            if i < j:
                res[i], res[j] = res[j], res[i]
        length = 2
        while length <= n:
            w_len = pow(root, n // length, q)
            for i in range(0, n, length):
                w = 1
                for k in range(length // 2):
                    u, v = res[i + k], (res[i + k + length // 2] * w) % q
                    res[i + k] = (u + v) % q
                    res[i + k + length // 2] = (u - v) % q
                    w = (w * w_len) % q
            length <<= 1
        return res

    fa, fb = _ntt(a, omega), _ntt(b, omega)
    fc = [(fa[i] * fb[i]) % q for i in range(n)]
    inv_n = pow(n, q - 2, q)
    inv_omega = pow(omega, q - 2, q)
    return [(x * inv_n) % q for x in _ntt(fc, inv_omega)]

def _two_sum(a, b):
    s = a + b
    v = s - a
    return s, (a - (s - v)) + (b - v)

def _two_prod(a, b):
    p = a * b
    ca, cb = _SPLIT * a, _SPLIT * b
    ah, bh = ca - (ca - a), cb - (cb - b)
    al, bl = a - ah, b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl

def poly_mod_quad_fast(poly, S, P):
    r0, r1 = 0.0, 0.0
    for coeff in poly:
        new_r0 = coeff - S * r0 - P * r1
        r1 = r0
        r0 = new_r0
    return np.array([r1, r0])

def poly_mod_quad_eft(poly, S, P, return_dd=False):
    r0 = e0 = r1 = e1 = 0.0
    for c in poly:
        ps, eps = _two_prod(-S, r0)
        pp, epp = _two_prod(-P, r1)
        s1, es1 = _two_sum(c, ps)
        nro, es2 = _two_sum(s1, pp)
        neo = es1 + es2 + eps + epp - S * e0 - P * e1
        nro, neo = _two_sum(nro, neo)
        r1, e1, r0, e0 = r0, e0, nro, neo
    return ((r1, e1), (r0, e0)) if return_dd else np.array([r1 + e1, r0 + e0])

def poly_mul_all_direct(blocks):
    res = np.array([1.0])
    for S, P in blocks:
        res = np.convolve(res, [1.0, S, P])
    return res

def compute_optimal_scale(P_unitaire):
    n = len(P_unitaire) - 1
    ratios = [abs(P_unitaire[k]) ** (1.0 / k) for k in range(1, n + 1) if abs(P_unitaire[k]) > 1e-30]
    if not ratios:
        return 1.0
    return float(np.clip(np.exp(np.mean(np.log(ratios))), 1e-8, 1e8))

def newton_polygon_initial_blocks(P_unitaire):
    n = len(P_unitaire) - 1
    m = n // 2
    pts = []
    for k in range(n + 1):
        val = abs(P_unitaire[k])
        if val > 1e-300:
            pts.append((k, np.log(val)))
        elif k == 0 or k == n:
            pts.append((k, -700.0))
    hull = []
    for p in pts:
        while len(hull) >= 2:
            x1, y1 = hull[-2]
            x2, y2 = hull[-1]
            x3, y3 = p
            if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) >= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    radii = []
    for i in range(len(hull) - 1):
        k1, y1 = hull[i]
        k2, y2 = hull[i + 1]
        count = k2 - k1
        r_seg = np.exp((y2 - y1) / count)
        radii.extend([r_seg] * count)
    blocks = np.zeros((m, 2))
    for j in range(m):
        r_avg = np.sqrt(radii[2 * j] * radii[2 * j + 1])
        r_j = r_avg * (1.0 + 0.08 * np.cos(2.0 * np.pi * j / m))
        theta_j = np.pi * (j + 0.5) / m + 0.13 / m
        blocks[j, 0] = -2.0 * r_j * np.cos(theta_j)
        blocks[j, 1] = r_j ** 2
    return blocks

def repulsion_grad_hess_pos(j, blocks, eps_r):
    Sj, Pj = blocks[j]
    grad, H = np.zeros(2), np.zeros((2, 2))
    for k, (Sk, Pk) in enumerate(blocks):
        if k == j:
            continue
        d = np.array([Sj - Sk, Pj - Pk])
        denom = np.dot(d, d) + eps_r
        grad += -2.0 * d / (denom ** 2)
        H += (-2.0 * np.eye(2) / (denom ** 2)) + (8.0 * np.outer(d, d) / (denom ** 3))
    H = 0.5 * (H + H.T)
    w, v = np.linalg.eigh(H)
    return grad, v @ np.diag(np.maximum(w, 0.0)) @ v.T

def _solve_block_step(j, blocks, E, Qj, alpha, eps_r, mu_t, rel_err):
    Sj, Pj = blocks[j]
    mod_fn = poly_mod_quad_eft if rel_err <= 1e-8 else poly_mod_quad_fast
    Rj = mod_fn(E, Sj, Pj)
    Jj = np.column_stack([mod_fn(np.append(Qj, 0.0), Sj, Pj), mod_fn(Qj, Sj, Pj)])
    gamma_j = (alpha / (1e-4 + abs(np.linalg.det(Jj)))) * np.tanh(rel_err ** 2)
    g_phi, H_pos = repulsion_grad_hess_pos(j, blocks, eps_r)
    A_star = Jj.T @ Jj + gamma_j * H_pos + mu_t * np.eye(2)
    return np.linalg.lstsq(A_star, -(Jj.T @ Rj) - gamma_j * g_phi, rcond=None)[0]

def mbc_annealing_v5(P_coeffs, max_iter=1500, tol=1e-13):
    P_orig = np.asarray(P_coeffs, dtype=float)
    P_orig = P_orig / P_orig[0]
    is_odd = ((len(P_orig) - 1) % 2 != 0)
    if is_odd:
        P_orig = np.append(P_orig, 0.0)
    n = len(P_orig) - 1
    rho = compute_optimal_scale(P_orig)
    P_curr = np.array([P_orig[k] / (rho ** k) for k in range(n + 1)])
    active = newton_polygon_initial_blocks(P_curr)
    for t in range(max_iter):
        m_act = len(active)
        norm_P = np.linalg.norm(P_curr)
        P_prod = poly_mul_all_direct(active)
        E = P_curr - P_prod
        norm_E = np.linalg.norm(E)
        rel_err = norm_E / norm_P
        if rel_err < tol:
            break
        alpha = 1.0 / m_act
        eps_r = min(1e-2, 0.1 * rel_err) + 1e-9
        mu_t = min(1e-1, 0.1 * (rel_err ** 2)) + 1e-15
        for j in range(m_act):
            Qj = poly_mul_all_direct([active[k] for k in range(m_act) if k != j])
            delta = _solve_block_step(j, active, E, Qj, alpha, eps_r, mu_t, rel_err)
            step = 1.0
            norm_Ec = np.linalg.norm(E)
            for _ in range(8):
                cand_p = np.convolve(Qj, [1.0, active[j, 0] + step * delta[0], active[j, 1] + step * delta[1]])
                if np.linalg.norm(P_curr - cand_p) < norm_Ec:
                    break
                step *= 0.5
            active[j] += step * delta
            E = P_curr - poly_mul_all_direct(active)
    active[:, 0] *= rho
    active[:, 1] *= rho ** 2
    back_err = np.linalg.norm(P_orig - poly_mul_all_direct(active)) / np.linalg.norm(P_orig)
    return active, back_err, t + 1, is_odd

def certify_blocks_smale(blocks, P_unit):
    ALPHA_SMALE = 3.0 - 2.0 * np.sqrt(2.0)
    n, m = len(P_unit) - 1, len(blocks)
    coeffs_asc = P_unit[::-1]
    certs = []
    for j in range(m):
        Sj, Pj = blocks[j]
        Qj = poly_mul_all_direct([blocks[k] for k in range(m) if k != j])
        Rj = poly_mod_quad_eft(P_unit, Sj, Pj)
        Jj = np.column_stack([poly_mod_quad_eft(np.append(Qj, 0.0), Sj, Pj), poly_mod_quad_eft(Qj, Sj, Pj)])
        _, svals, _ = np.linalg.svd(Jj)
        rho_j = 0.5 * (abs(Sj) + np.sqrt(abs(Sj**2 - 4.0 * Pj)))
        r_scale = max(1.0, rho_j)
        if svals[-1] > 1e-13:
            beta_j = np.linalg.norm(np.linalg.lstsq(Jj, Rj, rcond=None)[0])
            M_j = sum(0.5 * i * (i - 1) * abs(coeffs_asc[i]) * (r_scale ** (i - 2)) for i in range(2, n + 1))
            gamma_j = max(1.0, (1.0 / svals[-1]) * M_j * np.sqrt(1.0 + r_scale**2))
            alpha_j = beta_j * gamma_j
            certs.append({"S": float(Sj), "P": float(Pj), "alpha": float(alpha_j), "certified": bool(alpha_j < ALPHA_SMALE)})
        else:
            certs.append({"S": float(Sj), "P": float(Pj), "alpha": float(np.inf), "certified": False})
    return certs

def aberth_ehrlich_fast_refinement(roots_approx, coeffs, tol=1e-15, max_iter=50):
    z = np.asarray(roots_approx, dtype=complex).copy()
    c = np.asarray(coeffs, dtype=complex)
    c = c / c[0]
    n = len(c) - 1
    for _ in range(max_iter):
        p_vals = np.ones_like(z) * c[0]
        p_deriv = np.zeros_like(z)
        for k in range(1, n + 1):
            p_deriv = p_deriv * z + p_vals
            p_vals = p_vals * z + c[k]
        active = np.abs(p_vals) > 1e-300
        if not np.any(active):
            break
        newton_step = np.zeros_like(z)
        newton_step[active] = p_vals[active] / p_deriv[active]
        Z_diff = z[:, np.newaxis] - z[np.newaxis, :]
        np.fill_diagonal(Z_diff, 1.0)
        inv_diffs = 1.0 / Z_diff
        np.fill_diagonal(inv_diffs, 0.0)
        denom = 1.0 - newton_step * np.sum(inv_diffs, axis=1)
        delta = np.where(np.abs(denom) > 1e-15, newton_step / denom, newton_step)
        z -= delta
        if np.max(np.abs(delta)) < tol * max(1.0, np.max(np.abs(z))):
            break
    back_err = np.linalg.norm(c - np.poly(z)) / np.linalg.norm(c)
    return z, back_err

def solve_vulcain_v5_1(P_coeffs):
    P_arr = np.asarray(P_coeffs, dtype=float)
    P_arr = P_arr / P_arr[0]
    blocks, err_mbc, iters, is_odd = mbc_annealing_v5(P_arr)
    certs = certify_blocks_smale(blocks, np.append(P_arr, 0.0) if is_odd else P_arr)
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

if __name__ == "__main__":
    w12 = np.poly(np.arange(1, 13, dtype=float))
    roots, err, certs = solve_vulcain_v5_1(w12)
    assert len(roots) == 12
    print(f"VULCAIN v5.1 (W_12) -> Backward Error: {err:.2e} | Blocs certifies Smale: {sum(c['certified'] for c in certs)}/{len(certs)}")

