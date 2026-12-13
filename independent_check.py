#!/usr/bin/env python3
"""Independent numerical cross-check for PC-90036 (NumPy + SciPy).

Shares zero polynomial/Bernstein code with verify.py. Directly constructs
orthonormal (e_+, e_x) bases of T_n, builds 4x2 response matrices A(n), and
evaluates sigma_2(A(n)) = svd(A(n))[1] across S^2 (Fibonacci sphere + Nelder-Mead
continuous refinement). Also validates Theorems 1-3 and Proposition 5.
"""

from fractions import Fraction
import json
from pathlib import Path
import sys
import time
import numpy as np
from scipy.optimize import minimize


def fib_sphere(m_pts):
    idx = np.arange(m_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / m_pts)
    theta = np.pi * (1.0 + np.sqrt(5.0)) * idx
    return np.column_stack([
        np.sin(phi) * np.cos(theta),
        np.sin(phi) * np.sin(theta),
        np.cos(phi),
    ])


def build_tn_bases(sky):
    """Vectorized orthonormal (e_+, e_x) basis tensors in T_n for each n in sky."""
    m_pts = len(sky)
    ref = np.zeros_like(sky)
    mask = np.abs(sky[:, 0]) < 0.9
    ref[mask, 0] = 1.0
    ref[~mask, 1] = 1.0
    u = np.cross(sky, ref)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(sky, u)
    bases = np.empty((m_pts, 2, 3, 3), dtype=np.float64)
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    bases[:, 0] = (np.einsum("mi,mj->mij", u, u) - np.einsum("mi,mj->mij", v, v)) * inv_sqrt2
    bases[:, 1] = (np.einsum("mi,mj->mij", u, v) + np.einsum("mi,mj->mij", v, u)) * inv_sqrt2
    return bases


def sigma2_at_direction(Ds, n_vec):
    n = n_vec / np.linalg.norm(n_vec)
    ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(n, ref)
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    ep = (np.outer(u, u) - np.outer(v, v)) / np.sqrt(2.0)
    ec = (np.outer(u, v) + np.outer(v, u)) / np.sqrt(2.0)
    A = np.empty((len(Ds), 2), dtype=np.float64)
    for i, D in enumerate(Ds):
        A[i, 0] = np.sum(D * ep)
        A[i, 1] = np.sum(D * ec)
    return float(np.linalg.svd(A, compute_uv=False)[1])


def continuous_sky_min(Ds, sky, bases, n_starts=6):
    """Evaluate sigma_2 on dense Fibonacci sky and polish lowest valleys."""
    A_all = np.einsum("ijk,mpjk->mip", Ds, bases)
    G = np.einsum("mip,miq->mpq", A_all, A_all)
    tr = G[:, 0, 0] + G[:, 1, 1]
    det = G[:, 0, 0] * G[:, 1, 1] - G[:, 0, 1] ** 2
    disc = np.maximum(0.0, tr * tr - 4.0 * det)
    s2_grid = np.sqrt(np.maximum(0.0, 0.5 * (tr - np.sqrt(disc))))

    Ds_flat = Ds.reshape(len(Ds), 9)
    inv_sqrt2 = 0.7071067811865475

    def fast_obj(x):
        n = x / np.linalg.norm(x)
        ref = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = np.cross(n, ref)
        u /= np.linalg.norm(u)
        v = np.cross(n, u)
        ep = (np.outer(u, u) - np.outer(v, v)) * inv_sqrt2
        ec = (np.outer(u, v) + np.outer(v, u)) * inv_sqrt2
        a0 = Ds_flat @ ep.ravel()
        a1 = Ds_flat @ ec.ravel()
        g00 = float(a0 @ a0)
        g11 = float(a1 @ a1)
        g01 = float(a0 @ a1)
        return float(np.sqrt(max(0.0, 0.5 * (g00 + g11 - np.sqrt(max(0.0, (g00 - g11) ** 2 + 4.0 * g01 ** 2))))))

    idx_top = np.argsort(s2_grid)[:n_starts]
    best_s2 = float(s2_grid[idx_top[0]])
    best_n = sky[idx_top[0]].copy()
    for idx in idx_top:
        res = minimize(
            fast_obj,
            sky[idx],
            method="Nelder-Mead",
            options={"xatol": 1e-13, "fatol": 1e-14, "maxiter": 250},
        )
        if res.fun < best_s2:
            best_s2 = float(res.fun)
            best_n = res.x / np.linalg.norm(res.x)
    svd_check = sigma2_at_direction(Ds, best_n)
    return svd_check, best_n


def batched_random_so3(rng, count):
    M = rng.standard_normal((count, 3, 3))
    Q, R = np.linalg.qr(M)
    signs = np.sign(np.diagonal(R, axis1=1, axis2=2))
    signs[signs == 0] = 1.0
    Q = Q * signs[:, None, :]
    det = np.linalg.det(Q)
    Q[det < 0, :, 0] *= -1.0
    return Q


def main():
    t0 = time.time()
    cert_path = Path(__file__).resolve().parent / "submission" / "certificate.json"
    with cert_path.open("r", encoding="utf-8") as f:
        cert = json.load(f)

    print("=== PC-90036 INDEPENDENT SVD & MONTE CARLO CROSS-CHECK ===")

    sky50 = fib_sphere(50000)
    bases50 = build_tn_bases(sky50)

    # 1. Exact rational N_rat check
    Ds_rat = np.array(
        [[[float(Fraction(x)) for x in row] for row in d["D"]] for d in cert["detectors_rational"]],
        dtype=np.float64,
    )
    m_rat, n_rat = continuous_sky_min(Ds_rat, sky50, bases50, n_starts=8)
    print(f"[1/6] N_rat 50k-sky + Nelder-Mead min: m = {m_rat:.12f} at n = {np.round(n_rat, 6)}")
    assert m_rat > 0.406951, f"Expected m_rat > 0.406951, got {m_rat}"
    assert m_rat < 0.406952, f"Expected m_rat < 0.406952, got {m_rat}"

    # 2. Baseline Example 5 check
    Ds_ex5 = np.array([
        [[0, 0.5, 0], [0.5, 0, 0], [0, 0, 0]],
        [[0, 0, 0.5], [0, 0, 0], [0.5, 0, 0]],
        [[0, 0, 0], [0, 0, 0.5], [0, 0.5, 0]],
        [[0.5, 0, 0], [0, -0.5, 0], [0, 0, 0]],
    ], dtype=np.float64)
    m_ex5, _ = continuous_sky_min(Ds_ex5, sky50, bases50, n_starts=6)
    expected_ex5 = 1.0 / (2.0 * np.sqrt(2.0))
    assert abs(m_ex5 - expected_ex5) < 1e-11, f"Ex5 mismatch: {m_ex5} vs {expected_ex5}"
    print(f"[2/6] Baseline Example 5 check: m = {m_ex5:.12f} == 1/(2*sqrt(2)) ({expected_ex5:.12f})")

    # 3. C2 numerical candidate N_* check
    Ds_star = np.array([
        0.5 * (np.outer(d["a"], d["a"]) - np.outer(d["b"], d["b"]))
        for d in cert["numerical_c2_candidate"]["detectors"]
    ], dtype=np.float64)
    m_star, n_star = continuous_sky_min(Ds_star, sky50, bases50, n_starts=8)
    print(f"[3/6] C2 candidate N_* check: m = {m_star:.12f} at n = {np.round(n_star, 6)}")

    # 4. Theorem 1 & Theorem 2 batched Monte Carlo checks (2,000 random networks)
    E5 = np.array([
        [[1/np.sqrt(3), 0, 0], [0, 1/np.sqrt(3), 0], [0, 0, -2/np.sqrt(3)]],
        [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
    ], dtype=np.float64) / np.sqrt(2.0)

    sky600 = fib_sphere(600)
    bases600 = build_tn_bases(sky600)
    B5_600 = np.einsum("aij,mpij->amp", E5, bases600).reshape(5, -1)

    rng = np.random.default_rng(202612)
    # 1,000 random L-shaped networks + 1,000 random general trace-free networks
    Q_all = batched_random_so3(rng, 4000).reshape(1000, 4, 3, 3)
    a_all, b_all = Q_all[:, :, :, 0], Q_all[:, :, :, 1]
    Ds_L = 0.5 * (np.einsum("ndi,ndj->ndij", a_all, a_all) - np.einsum("ndi,ndj->ndij", b_all, b_all))
    D5_L = np.einsum("aij,ndij->nda", E5, Ds_L)

    D5_G = rng.standard_normal((1000, 4, 5))
    D5_G *= np.sqrt(2.0 / np.sum(D5_G * D5_G, axis=(1, 2), keepdims=True))
    D5_all = np.concatenate([D5_L, D5_G], axis=0)  # (2000, 4, 5)
    s4_all = np.linalg.svd(D5_all, compute_uv=False)[:, 3]

    max_ratio_s4 = 0.0
    max_general_m = 0.0
    for start in range(0, 2000, 500):
        D5_b = D5_all[start:start + 500]
        s4_b = s4_all[start:start + 500]
        A_b = np.einsum("nda,amp->ndmp", D5_b, B5_600.reshape(5, 600, 2))
        G_b = np.einsum("ndmp,ndmq->nmpq", A_b, A_b)
        tr_b = G_b[:, :, 0, 0] + G_b[:, :, 1, 1]
        det_b = G_b[:, :, 0, 0] * G_b[:, :, 1, 1] - G_b[:, :, 0, 1] ** 2
        lam_b = 0.5 * (tr_b - np.sqrt(np.maximum(0.0, tr_b * tr_b - 4.0 * det_b)))
        m_b = np.sqrt(np.maximum(0.0, np.min(lam_b, axis=1)))
        for k in range(len(m_b)):
            m_val = float(m_b[k])
            s4 = float(s4_b[k])
            if m_val > s4 or m_val > 1.0 / np.sqrt(5.0):
                Ds_k = np.einsum("da,aij->dij", D5_b[k], E5)
                m_val, _ = continuous_sky_min(Ds_k, sky600, bases600, n_starts=4)
            assert m_val <= s4 + 1e-12, f"Theorem 1 violated: m={m_val} > s4={s4}"
            assert m_val <= 1.0 / np.sqrt(5.0) + 1e-12, f"Theorem 2 violated: m={m_val} > 1/sqrt(5)"
            max_ratio_s4 = max(max_ratio_s4, m_val / max(s4, 1e-15))
            max_general_m = max(max_general_m, m_val)

    H = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]], dtype=np.float64)
    D5_gen = 0.5 * np.column_stack([
        np.zeros(4),
        (2.0 / np.sqrt(5.0)) * H[:, 0],
        (2.0 / np.sqrt(5.0)) * H[:, 1],
        (1.0 / np.sqrt(5.0)) * H[:, 2],
        (1.0 / np.sqrt(5.0)) * H[:, 3],
    ])
    Ds_gen = np.einsum("da,aij->dij", D5_gen, E5)
    A_gen = np.einsum("ijk,mpjk->mip", Ds_gen, bases50[:1000])
    svals_gen = np.linalg.svd(A_gen, compute_uv=False)
    expected_s = np.sqrt((1.0 + 3.0 * sky50[:1000, 2] ** 2) / 5.0)
    err_gen = max(
        float(np.max(np.abs(svals_gen[:, 0] - expected_s))),
        float(np.max(np.abs(svals_gen[:, 1] - expected_s))),
    )
    assert err_gen < 1e-14, f"Hadamard formula error {err_gen}"
    print(f"[4/6] Theorems 1 & 2 Monte Carlo (2,000 nets + Hadamard): max m/s4={max_ratio_s4:.6f} <= 1, max m={max_general_m:.6f} <= 1/sqrt(5), Hadamard err={err_gen:.2e}")

    # 5. Theorem 3 isotropy residual check (multi-start BFGS)
    def iso_res(x):
        al, be = x[:4], x[4:]
        c, s = np.cos(be), np.sin(be)
        u = np.exp(1j * al)
        return (
            (np.sum(s ** 2) - 0.8) ** 2
            + abs(np.sum((s ** 2) * (u ** 2))) ** 2
            + abs(np.sum((c ** 2) * (u ** 4))) ** 2
            + abs(np.sum((c * s) * u)) ** 2
            + abs(np.sum((c * s) * (u ** 3))) ** 2
        )

    min_res = 1e9
    for _ in range(30):
        r = minimize(iso_res, rng.uniform(0, 2 * np.pi, 8), method="BFGS")
        min_res = min(min_res, float(r.fun))
    assert min_res > 0.2, f"Unexpectedly small isotropy residual: {min_res}"
    print(f"[5/6] Theorem 3 isotropy equations residual lower check (30 starts): min ||R||^2 = {min_res:.6f} > 0.2")

    # 6. Proposition 5 perturbation stability check (200 SO(3)^4 perturbations around N_rat)
    arms_rat = np.array([
        [
            [float(Fraction(v)) for v in d["a"]],
            [float(Fraction(v)) for v in d["b"]],
        ]
        for d in cert["detectors_rational"]
    ], dtype=np.float64)  # (4, 2, 3)

    sky2000 = fib_sphere(2000)
    bases2000 = build_tn_bases(sky2000)
    B5_2k = np.einsum("aij,mpij->amp", E5, bases2000)
    m_rat_2k, _ = continuous_sky_min(Ds_rat, sky2000, bases2000, n_starts=6)

    n_pert = 200
    Ds_pert_all = np.empty((n_pert, 4, 3, 3), dtype=np.float64)
    bounds_all = np.empty(n_pert, dtype=np.float64)
    for k in range(n_pert):
        eps = rng.uniform(0.002, 0.05)
        lip_sq = 0.0
        for i in range(4):
            axis = rng.standard_normal(3)
            axis /= np.linalg.norm(axis)
            ang = eps * rng.standard_normal()
            Kmat = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
            R_pert = np.eye(3) + np.sin(ang) * Kmat + (1.0 - np.cos(ang)) * (Kmat @ Kmat)
            a0, b0 = arms_rat[i, 0], arms_rat[i, 1]
            ap, bp = R_pert @ a0, R_pert @ b0
            Ds_pert_all[k, i] = 0.5 * (np.outer(ap, ap) - np.outer(bp, bp))
            sin_a = np.sin(np.arccos(np.clip(np.dot(a0, ap), -1.0, 1.0)))
            sin_b = np.sin(np.arccos(np.clip(np.dot(b0, bp), -1.0, 1.0)))
            lip_sq += 0.5 * (sin_a + sin_b) ** 2
        bounds_all[k] = np.sqrt(lip_sq)

    D5_pert = np.einsum("aij,ndij->nda", E5, Ds_pert_all)
    A_p = np.einsum("nda,amp->ndmp", D5_pert, B5_2k)
    G_p = np.einsum("ndmp,ndmq->nmpq", A_p, A_p)
    tr_p = G_p[:, :, 0, 0] + G_p[:, :, 1, 1]
    det_p = G_p[:, :, 0, 0] * G_p[:, :, 1, 1] - G_p[:, :, 0, 1] ** 2
    lam_p = 0.5 * (tr_p - np.sqrt(np.maximum(0.0, tr_p * tr_p - 4.0 * det_p)))
    idx_min = np.argmin(lam_p, axis=1)

    max_lip_ratio = 0.0
    for k in range(n_pert):
        Ds_flat_k = Ds_pert_all[k].reshape(4, 9)
        def fast_s2(v3):
            nv = v3 / np.linalg.norm(v3)
            rf = np.array([1.0, 0.0, 0.0]) if abs(nv[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            uu = np.cross(nv, rf); uu /= np.linalg.norm(uu)
            vv = np.cross(nv, uu)
            ep = (np.outer(uu, uu) - np.outer(vv, vv)) * 0.7071067811865475
            ec = (np.outer(uu, vv) + np.outer(vv, uu)) * 0.7071067811865475
            a0 = Ds_flat_k @ ep.ravel()
            a1 = Ds_flat_k @ ec.ravel()
            g00 = float(a0 @ a0); g11 = float(a1 @ a1); g01 = float(a0 @ a1)
            return float(np.sqrt(max(0.0, 0.5 * (g00 + g11 - np.sqrt(max(0.0, (g00 - g11)**2 + 4.0*g01**2))))))
        m_pert = minimize(
            fast_s2,
            sky2000[idx_min[k]],
            method="Nelder-Mead",
            options={"xatol": 1e-10, "fatol": 1e-11, "maxiter": 80},
        ).fun
        diff = abs(m_rat_2k - m_pert)
        bound = float(bounds_all[k])
        assert diff <= bound + 1e-9, f"Proposition 5 violated: {diff} > {bound}"
        max_lip_ratio = max(max_lip_ratio, diff / max(bound, 1e-15))
    print(f"[6/6] Proposition 5 perturbation modulus (200 SO(3)^4 perturbations): max |dm|/bound = {max_lip_ratio:.6f} <= 1")

    elapsed = time.time() - t0
    print(f"Elapsed: {elapsed:.3f}s")
    print("ALL INDEPENDENT SVD & MONTE CARLO CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
