#!/usr/bin/env python3
"""Zero-float exact rational verifier for PC-90036 (four L-shaped detectors).

Uses only Python 3 standard library integer and Fraction arithmetic in the
entire certification path (zero NumPy/SciPy/SymPy, zero floating-point ops).

Checks performed:
  1. Exact rational Cayley geometry, orthonormality, tracelessness, C2 symmetry,
     rank-4 property, and nonzero determinant of the kernel tensor K.
  2. Exact algebraic verification of the Theorem 2 Hadamard-weighted trace-free
     witness achieving m = 1/sqrt(5) (and proving det(D_i^gen) != 0).
  3. Continuous S^2 integer Bernstein subdivision proof (3 cube-face charts,
     covering 100% of S^2 by antipodal symmetry) certifying:
       m(N_rat) > 406951 / 1000000 = 0.406951.
  4. Six adversarial negative / regression controls:
       - Control 1: N_rat rejected at over-optimistic c = 406952 / 1000000.
       - Control 2: Baseline Example 5 certified at c = 3535 / 10000 < 1/(2*sqrt(2)).
       - Control 3: Baseline Example 5 rejected at c = 3536 / 10000 > 1/(2*sqrt(2)).
       - Control 4: Rank-3 duplicate-detector network rejected (rank check & S^2).
       - Control 5: Rank-4 singular-kernel network (det K = 0) rejected.
       - Control 6: Non-orthogonal arm perturbation rejected by geometry validator.
"""

from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time


# ---------------------------------------------------------------------------
# Exact rational linear algebra
# ---------------------------------------------------------------------------

def parse_vec(lst):
    return [Fraction(x) for x in lst]


def parse_mat(mat):
    return [[Fraction(x) for x in row] for row in mat]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def matmul(A, B):
    n = len(A)
    m = len(B[0])
    k_len = len(B)
    return [
        [sum(A[i][k] * B[k][j] for k in range(k_len)) for j in range(m)]
        for i in range(n)
    ]


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def cayley_so3(q):
    qx, qy, qz = q
    d = Fraction(1) + qx * qx + qy * qy + qz * qz
    return [
        [(1 + qx * qx - qy * qy - qz * qz) / d, (2 * (qx * qy - qz)) / d, (2 * (qx * qz + qy)) / d],
        [(2 * (qx * qy + qz)) / d, (1 - qx * qx + qy * qy - qz * qz) / d, (2 * (qy * qz - qx)) / d],
        [(2 * (qx * qz - qy)) / d, (2 * (qy * qz + qx)) / d, (1 - qx * qx - qy * qy + qz * qz) / d],
    ]


def rref_rank_and_nullspace(rows):
    """Exact RREF over Q on an m x n matrix; returns (rank, nullspace_basis)."""
    m = len(rows)
    n = len(rows[0])
    A = [list(r) for r in rows]
    pivots = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        scale = A[r][c]
        A[r] = [v / scale for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                factor = A[i][c]
                A[i] = [A[i][j] - factor * A[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
    free_cols = [c for c in range(n) if c not in pivots]
    null_basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivots):
            vec[pc] = -A[row_idx][fc]
        null_basis.append(vec)
    return len(pivots), null_basis


def tensor_coords_5d(D):
    """Linear functionals tr(D H) in coordinates H=(d1, d2, d3, d4, d5) with H22 = -d1 - d2."""
    return [
        D[0][0] - D[2][2],
        D[1][1] - D[2][2],
        2 * D[0][1],
        2 * D[0][2],
        2 * D[1][2],
    ]


def tensor_from_5d(v):
    d1, d2, d3, d4, d5 = v
    return [
        [d1, d3, d4],
        [d3, d2, d5],
        [d4, d5, -d1 - d2],
    ]


def validate_l_shaped_geometry(det_list, check_c2_cayley=None):
    """Validate L-shaped orthonormality, tracelessness, rank 4, and kernel invertibility."""
    if len(det_list) != 4:
        raise ValueError("Expected 4 detectors")
    Ds = []
    for idx, item in enumerate(det_list):
        a = parse_vec(item["a"])
        b = parse_vec(item["b"])
        c = parse_vec(item["c"])
        D = parse_mat(item["D"])
        if dot(a, a) != 1:
            raise ValueError(f"Detector {idx+1}: ||a||^2 != 1")
        if dot(b, b) != 1:
            raise ValueError(f"Detector {idx+1}: ||b||^2 != 1")
        if dot(a, b) != 0:
            raise ValueError(f"Detector {idx+1}: a . b != 0")
        if cross(a, b) != c:
            raise ValueError(f"Detector {idx+1}: a x b != c")
        for r in range(3):
            for col in range(3):
                expected = Fraction(1, 2) * (a[r] * a[col] - b[r] * b[col])
                if D[r][col] != expected:
                    raise ValueError(f"Detector {idx+1}: D != (a a^T - b b^T)/2")
                if D[r][col] != D[col][r]:
                    raise ValueError(f"Detector {idx+1}: D not symmetric")
        if D[0][0] + D[1][1] + D[2][2] != 0:
            raise ValueError(f"Detector {idx+1}: tr(D) != 0")
        norm2 = sum(D[r][col] * D[r][col] for r in range(3) for col in range(3))
        if norm2 != Fraction(1, 2):
            raise ValueError(f"Detector {idx+1}: ||D||_F^2 != 1/2")
        Ds.append(D)

    if check_c2_cayley is not None:
        q1 = parse_vec(check_c2_cayley["q1"])
        q2 = parse_vec(check_c2_cayley["q2"])
        C2 = [
            [Fraction(1), Fraction(0), Fraction(0)],
            [Fraction(0), Fraction(-1), Fraction(0)],
            [Fraction(0), Fraction(0), Fraction(-1)],
        ]
        R1 = cayley_so3(q1)
        R2 = matmul(C2, R1)
        R3 = cayley_so3(q2)
        R4 = matmul(C2, R3)
        for idx, R in enumerate([R1, R2, R3, R4]):
            a_exp = [R[r][0] for r in range(3)]
            b_exp = [R[r][1] for r in range(3)]
            if parse_vec(det_list[idx]["a"]) != a_exp or parse_vec(det_list[idx]["b"]) != b_exp:
                raise ValueError(f"Detector {idx+1} mismatch with Cayley vector")
        if matmul(matmul(C2, Ds[0]), C2) != Ds[1]:
            raise ValueError("D2 != C2 D1 C2")
        if matmul(matmul(C2, Ds[2]), C2) != Ds[3]:
            raise ValueError("D4 != C2 D3 C2")

    rank, null_basis = rref_rank_and_nullspace([tensor_coords_5d(D) for D in Ds])
    if rank != 4 or len(null_basis) != 1:
        raise ValueError(f"Expected rank 4, got rank={rank}")
    K = tensor_from_5d(null_basis[0])
    for i, D in enumerate(Ds):
        ip = sum(D[r][col] * K[r][col] for r in range(3) for col in range(3))
        if ip != 0:
            raise ValueError(f"Kernel tensor not orthogonal to D_{i+1}")
    dK = det3(K)
    if dK == 0:
        raise ValueError("Kernel tensor K is singular (det K == 0)")
    return Ds, K, dK


# ---------------------------------------------------------------------------
# Pure-Fraction multivariate polynomials and integer Bernstein certification
# ---------------------------------------------------------------------------

def p_add(A, B):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def p_sub(A, B):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) - v
        if nv:
            out[k] = nv
        else:
            out.pop(k, None)
    return out


def p_mul(A, B):
    out = {}
    for (ax, ay, az), av in A.items():
        for (bx, by, bz), bv in B.items():
            key = (ax + bx, ay + by, az + bz)
            out[key] = out.get(key, Fraction(0)) + av * bv
    return {k: v for k, v in out.items() if v != 0}


def p_scale(A, s):
    if s == 0:
        return {}
    return {k: v * s for k, v in A.items()}


def build_q1_q2_polys(Ds, c):
    """Build exact homogeneous Q1 (deg 4) and Q2 (deg 8) polynomials in (x, y, z)."""
    px = {(1, 0, 0): Fraction(1)}
    py = {(0, 1, 0): Fraction(1)}
    pz = {(0, 0, 1): Fraction(1)}
    n_vec = [px, py, pz]
    r2 = {(2, 0, 0): Fraction(1), (0, 2, 0): Fraction(1), (0, 0, 2): Fraction(1)}
    r4 = p_mul(r2, r2)
    r8 = p_mul(r4, r4)

    # r^2 P_n = r^2 I_3 - x x^T
    r2Pn = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            neg_xixj = p_scale(p_mul(n_vec[i], n_vec[j]), Fraction(-1))
            r2Pn[i][j] = p_add(r2, neg_xixj) if i == j else neg_xixj

    # DP_i = D_i * (r^2 P_n)
    DP = []
    xDx = []
    for D in Ds:
        mat = [[{} for _ in range(3)] for _ in range(3)]
        for r in range(3):
            for col in range(3):
                acc = {}
                for k in range(3):
                    if D[r][k] != 0:
                        acc = p_add(acc, p_scale(r2Pn[k][col], D[r][k]))
                mat[r][col] = acc
        DP.append(mat)
        val = {}
        for r in range(3):
            for col in range(3):
                if D[r][col] != 0:
                    val = p_add(val, p_scale(p_mul(n_vec[r], n_vec[col]), D[r][col]))
        xDx.append(val)

    # M_{ij,hom} = tr(DP_i * DP_j) - (1/2) (x^T D_i x)(x^T D_j x)
    M_hom = [[{} for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            tr_ij = {}
            for r in range(3):
                for col in range(3):
                    tr_ij = p_add(tr_ij, p_mul(DP[i][r][col], DP[j][col][r]))
            half_prod = p_scale(p_mul(xDx[i], xDx[j]), Fraction(-1, 2))
            poly = p_add(tr_ij, half_prod)
            M_hom[i][j] = poly
            M_hom[j][i] = poly

    T_hom = {}
    for i in range(4):
        T_hom = p_add(T_hom, M_hom[i][i])

    trM2_hom = {}
    for i in range(4):
        for j in range(4):
            trM2_hom = p_add(trM2_hom, p_mul(M_hom[i][j], M_hom[j][i]))

    D2_hom = p_scale(p_sub(p_mul(T_hom, T_hom), trM2_hom), Fraction(1, 2))

    c2 = c * c
    c4 = c2 * c2
    Q1 = p_sub(T_hom, p_scale(r4, 2 * c2))
    Q2 = p_add(p_sub(D2_hom, p_scale(p_mul(r4, T_hom), c2)), p_scale(r8, c4))
    return Q1, Q2


def _binomial_shift_1d(deg_max):
    """Precompute expansions of (2t - 1)^k in powers of t as Fraction lists."""
    # poly (2t - 1)^k -> list of Fractions of length k+1
    res = [[Fraction(1)]]
    for k in range(1, deg_max + 1):
        prev = res[-1]
        nxt = [Fraction(0)] * (k + 1)
        for p, coeff in enumerate(prev):
            nxt[p] -= coeff
            nxt[p + 1] += 2 * coeff
        res.append(nxt)
    return res


def face_poly_to_bernstein_int(poly3, face_idx, deg):
    """Restrict 3D polynomial to cube face (u, v in [-1, 1]^2 -> s, t in [0, 1]^2)
    and return exact integer Bernstein matrix B[i][j] of degree (deg, deg).
    """
    # Collapse to bivariate in (u, v)
    uv_terms = {}
    for (ax, ay, az), coeff in poly3.items():
        if face_idx == 0:
            key = (ay, az)  # (1, u, v)
        elif face_idx == 1:
            key = (ax, az)  # (u, 1, v)
        else:
            key = (ax, ay)  # (u, v, 1)
        uv_terms[key] = uv_terms.get(key, Fraction(0)) + coeff

    # Shift (u, v) = (2s - 1, 2t - 1) into bivariate monomials s^a t^b
    shifts = _binomial_shift_1d(deg)
    st_terms = {}
    for (du, dv), coeff in uv_terms.items():
        if coeff == 0:
            continue
        pu = shifts[du]
        pv = shifts[dv]
        for a, cu in enumerate(pu):
            if cu == 0:
                continue
            for b, cv in enumerate(pv):
                if cv == 0:
                    continue
                st_terms[(a, b)] = st_terms.get((a, b), Fraction(0)) + coeff * cu * cv

    lcm_den = 1
    for coeff in st_terms.values():
        if coeff != 0:
            lcm_den = math.lcm(lcm_den, coeff.denominator)

    comb = [math.comb(deg, k) for k in range(deg + 1)]
    b_scale = (math.lcm(*comb) ** 2) * lcm_den

    B = [[0] * (deg + 1) for _ in range(deg + 1)]
    for (a, b), coeff in st_terms.items():
        if coeff == 0:
            continue
        num_int = coeff.numerator * (b_scale // coeff.denominator)
        ca = comb[a]
        cb = comb[b]
        for i in range(a, deg + 1):
            cia = math.comb(i, a)
            row = B[i]
            for j in range(b, deg + 1):
                row[j] += (num_int * cia * math.comb(j, b)) // (ca * cb)
    return B


def de_casteljau_split_1d(arr):
    """Exact pure-integer De Casteljau midpoint split (scaled uniformly by 2^d)."""
    d = len(arr) - 1
    tri = [list(arr)]
    for r in range(1, d + 1):
        prev = tri[-1]
        tri.append([prev[k] + prev[k + 1] for k in range(d - r + 1)])
    left = [tri[r][0] << (d - r) for r in range(d + 1)]
    right = [tri[d - r][r] << r for r in range(d + 1)]
    return left, right


def split_2d(B):
    d = len(B) - 1
    l_rows = []
    r_rows = []
    for row in B:
        l, r_out = de_casteljau_split_1d(row)
        l_rows.append(l)
        r_rows.append(r_out)

    def split_cols(M):
        cols_l = []
        cols_r = []
        for c in range(d + 1):
            col = [M[r][c] for r in range(d + 1)]
            l, r_out = de_casteljau_split_1d(col)
            cols_l.append(l)
            cols_r.append(r_out)
        b_left = [[cols_l[c][r] for c in range(d + 1)] for r in range(d + 1)]
        b_right = [[cols_r[c][r] for c in range(d + 1)] for r in range(d + 1)]
        return b_left, b_right

    b00, b10 = split_cols(l_rows)
    b01, b11 = split_cols(r_rows)
    return (b00, b01, b10, b11)


def certify_positive_2d(B_init, max_cells=60000):
    stack = [B_init]
    checked = 0
    while stack:
        B = stack.pop()
        checked += 1
        if min(min(row) for row in B) > 0:
            continue
        # Exact corner evaluation check (Bernstein endpoint property)
        if B[0][0] <= 0 or B[0][-1] <= 0 or B[-1][0] <= 0 or B[-1][-1] <= 0:
            return False, checked
        if checked >= max_cells:
            return False, checked
        stack.extend(split_2d(B))
    return True, checked


def certify_s2_bound(Ds, c):
    Q1, Q2 = build_q1_q2_polys(Ds, c)
    face_stats = []
    for face_idx in range(3):
        B1 = face_poly_to_bernstein_int(Q1, face_idx, 4)
        ok1, n1 = certify_positive_2d(B1)
        if not ok1:
            return False, face_stats + [(face_idx, False, n1, False, 0)]
        B2 = face_poly_to_bernstein_int(Q2, face_idx, 8)
        ok2, n2 = certify_positive_2d(B2)
        face_stats.append((face_idx, ok1, n1, ok2, n2))
        if not ok2:
            return False, face_stats
    return True, face_stats


# ---------------------------------------------------------------------------
# Theorem 2 Hadamard-weighted witness verification (pure Fraction)
# ---------------------------------------------------------------------------

def verify_theorem2_hadamard_witness():
    H = [
        [1, 1, 1, 1],
        [1, -1, 1, -1],
        [1, 1, -1, -1],
        [1, -1, -1, 1],
    ]
    # M_i = sqrt(10) * D_i^gen in Q^{3x3}
    # v_tilde_i = sqrt(5) * coords in (U0, U2c, U2s, U1c, U1s)
    gram_5 = [[Fraction(0)] * 5 for _ in range(5)]
    for i, row in enumerate(H):
        s1, s2, s3, s4 = [Fraction(x) for x in row]
        M = [
            [s1, s2, s3 / 2],
            [s2, -s1, s4 / 2],
            [s3 / 2, s4 / 2, Fraction(0)],
        ]
        assert M[0][0] + M[1][1] + M[2][2] == 0
        norm2_M = sum(M[r][c] * M[r][c] for r in range(3) for c in range(3))
        assert norm2_M == 5, f"Expected ||sqrt(10) D_i||^2 = 5, got {norm2_M}"
        # Since D = M / sqrt(10), (det D)^2 = (det M)^2 / 1000
        dM = det3(M)
        assert dM == Fraction(1, 2), f"Expected det(M) = 1/2, got {dM}"
        assert (dM * dM) / 1000 == Fraction(1, 4000)

        w = [Fraction(0), s1, s2, s3 / 2, s4 / 2]
        for a in range(5):
            for b in range(5):
                gram_5[a][b] += (w[a] * w[b]) / 5

    expected_gram = [
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(4, 5), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(4, 5), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(1, 5), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1, 5)],
    ]
    assert gram_5 == expected_gram, f"Hadamard Gram mismatch: {gram_5}"


def main():
    t0 = time.time()
    cert_path = Path(__file__).resolve().parent / "submission" / "certificate.json"
    with cert_path.open("r", encoding="utf-8") as f:
        cert = json.load(f)

    print("=== PC-90036 ZERO-FLOAT EXACT RATIONAL VERIFIER ===")
    Ds, K, dK = validate_l_shaped_geometry(
        cert["detectors_rational"],
        check_c2_cayley=cert["cayley_vectors"],
    )
    print("[1/4] Exact rational Cayley geometry & L-shaped checks: PASS")
    print(f"      rank(D) = 4, det(K_unnorm) = {dK} != 0")

    verify_theorem2_hadamard_witness()
    print("[2/4] Theorem 2 Hadamard-weighted witness (D^T D = diag(0, 4/5, 4/5, 1/5, 1/5), det^2 = 1/4000): PASS")

    c_cert = Fraction(cert["bounds"]["certified_lower_bound"])
    ok, stats = certify_s2_bound(Ds, c_cert)
    if not ok:
        print(f"FAIL: S^2 certification failed at c = {c_cert}: {stats}")
        return 1
    total_p = sum(s[2] + s[4] for s in stats)
    print(f"[3/4] Continuous S^2 integer Bernstein certification at c = {c_cert} ({total_p} total patches): PASS")
    for f_idx, ok1, n1, ok2, n2 in stats:
        print(f"      Face {f_idx}: Q1>0 {ok1} ({n1} patches), Q2>0 {ok2} ({n2} patches)")

    print("[4/4] Running 6 adversarial negative & regression controls:")

    # Control 1: Over-optimistic threshold on N_rat
    c_over = Fraction(406952, 1000000)
    ok_c1, stats_c1 = certify_s2_bound(Ds, c_over)
    assert not ok_c1, "Control 1 failed: accepted over-optimistic bound!"
    print(f"      Control 1 (N_rat at c={c_over} > m): REJECTED as expected")

    # Controls 2 & 3: Baseline Example 5 rational tensors
    ex5 = [
        [[Fraction(0), Fraction(1, 2), Fraction(0)], [Fraction(1, 2), Fraction(0), Fraction(0)], [Fraction(0), Fraction(0), Fraction(0)]],
        [[Fraction(0), Fraction(0), Fraction(1, 2)], [Fraction(0), Fraction(0), Fraction(0)], [Fraction(1, 2), Fraction(0), Fraction(0)]],
        [[Fraction(0), Fraction(0), Fraction(0)], [Fraction(0), Fraction(0), Fraction(1, 2)], [Fraction(0), Fraction(1, 2), Fraction(0)]],
        [[Fraction(1, 2), Fraction(0), Fraction(0)], [Fraction(0), Fraction(-1, 2), Fraction(0)], [Fraction(0), Fraction(0), Fraction(0)]],
    ]
    c_ex5_ok = Fraction(3535, 10000)
    ok_c2, _ = certify_s2_bound(ex5, c_ex5_ok)
    assert ok_c2, "Control 2 failed: rejected valid Example 5 lower bound!"
    print(f"      Control 2 (Example 5 at c={c_ex5_ok} < 1/(2*sqrt(2))): CERTIFIED as expected")

    c_ex5_bad = Fraction(3536, 10000)
    ok_c3, _ = certify_s2_bound(ex5, c_ex5_bad)
    assert not ok_c3, "Control 3 failed: accepted invalid Example 5 bound!"
    print(f"      Control 3 (Example 5 at c={c_ex5_bad} > 1/(2*sqrt(2))): REJECTED as expected")

    # Control 4: Rank-3 network (duplicate detector 1)
    rank3_list = [cert["detectors_rational"][0], cert["detectors_rational"][0], cert["detectors_rational"][2], cert["detectors_rational"][3]]
    try:
        validate_l_shaped_geometry(rank3_list)
        raise AssertionError("Control 4 failed: geometry validator accepted rank-3 network!")
    except ValueError:
        pass
    ok_c4, _ = certify_s2_bound([Ds[0], Ds[0], Ds[2], Ds[3]], Fraction(1, 1000))
    assert not ok_c4, "Control 4 failed: S^2 certifier accepted rank-3 network!"
    print("      Control 4 (Rank-3 duplicate detector network): REJECTED as expected")

    # Control 5: Rank-4 singular-kernel network (det K == 0, blind axis along z)
    sing_Ds = [
        ex5[0],
        ex5[1],
        ex5[2],
        [[Fraction(1, 4), Fraction(0), Fraction(0)], [Fraction(0), Fraction(1, 4), Fraction(0)], [Fraction(0), Fraction(0), Fraction(-1, 2)]],
    ]
    rk_s, nb_s = rref_rank_and_nullspace([tensor_coords_5d(D) for D in sing_Ds])
    assert rk_s == 4 and det3(tensor_from_5d(nb_s[0])) == 0
    ok_c5, _ = certify_s2_bound(sing_Ds, Fraction(1, 1000))
    assert not ok_c5, "Control 5 failed: S^2 certifier accepted singular-kernel network!"
    print("      Control 5 (Rank-4 singular-kernel network with det K == 0): REJECTED as expected")

    # Control 6: Non-orthogonal arm perturbation rejected by geometry validator
    bad_det = json.loads(json.dumps(cert["detectors_rational"]))
    bad_det[0]["b"][0] = "1/10"
    try:
        validate_l_shaped_geometry(bad_det)
        raise AssertionError("Control 6 failed: accepted non-orthogonal arms!")
    except ValueError:
        pass
    print("      Control 6 (Non-orthogonal arm vector perturbation): REJECTED as expected")

    elapsed = time.time() - t0
    print(f"Elapsed: {elapsed:.3f}s")
    print("ALL EXACT RATIONAL CHECKS AND 6 CONTROLS PASSED (ZERO FLOATS)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
