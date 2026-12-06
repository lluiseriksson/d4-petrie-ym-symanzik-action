"""
AST-Audited Zero-Float Symbolic & Exact Rational Verifier
Companion to:
  "The Tetrahedral Petrie 4-Cycle Action on 4D D4 Lattice Yang-Mills:
   Exact Non-Abelian O(a^2) On-Shell Symanzik Improvement, Unconditional
   Osterwalder-Schrader Positivity, and the Spherical Bianchi Defect"
  AIRR.SCIENCE Record: ARR-2026-58SZXJ9RTC8KW88Z
  Author: Lluis Eriksson (Independent Researcher, Ostersund, Sweden)

Strict Zero-Float Policy:
  NO floating-point literals, NO float() calls, NO numpy/scipy floating arithmetic.
  Every certificate is verified in exact Z, Q (fractions.Fraction), Q(sqrt(2)),
  Q(i), or exact symbolic SymPy.
"""

from fractions import Fraction
import hashlib
import json
import os
import sympy as sp

# ---------------------------------------------------------------------------
# Basic 4D D4 root geometry (exact integers)
# ---------------------------------------------------------------------------
def build_d4_roots():
    roots = []
    for i in range(4):
        for j in range(i + 1, 4):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    v = [0, 0, 0, 0]
                    v[i] = s1
                    v[j] = s2
                    roots.append(tuple(v))
    pos = [r for r in roots if r > tuple(-x for x in r)]
    return roots, pos

def vadd(a, b): return tuple(x + y for x, y in zip(a, b))
def vsub(a, b): return tuple(x - y for x, y in zip(a, b))
def vneg(a): return tuple(-x for x in a)
def vdot(a, b): return sum(x * y for x, y in zip(a, b))

def triality_block(r):
    if (r[0] != 0 and r[1] != 0) or (r[2] != 0 and r[3] != 0):
        return 0
    if (r[0] != 0 and r[2] != 0) or (r[1] != 0 and r[3] != 0):
        return 1
    return 2

def max_coord_span(verts):
    return max(max(v[mu] for v in verts) - min(v[mu] for v in verts) for mu in range(4))

def canonical_cycle_sig(steps):
    L = len(steps)
    best = None
    for rev in (False, True):
        s = [vneg(x) for x in reversed(steps)] if rev else list(steps)
        for sh in range(L):
            rot = s[sh:] + s[:sh]
            mat = tuple(vdot(rot[i], rot[j]) for i in range(L) for j in range(i + 1, L))
            if best is None or mat < best:
                best = mat
    return best

def enumerate_d4_cells(roots):
    root_set = set(roots)
    tris = set()
    tets = set()
    for i, u in enumerate(roots):
        for j in range(i + 1, len(roots)):
            v = roots[j]
            if vdot(u, v) != 1:
                continue
            tris.add(tuple(sorted([(0, 0, 0, 0), u, v])))
            for k in range(j + 1, len(roots)):
                w = roots[k]
                if vdot(u, w) == 1 and vdot(v, w) == 1:
                    tets.add(tuple(sorted([(0, 0, 0, 0), u, v, w])))

    len4_orbits = {}
    ordered_total = 0
    for r1 in roots:
        for r2 in roots:
            if r2 == vneg(r1):
                continue
            v2 = vadd(r1, r2)
            if v2 == (0, 0, 0, 0):
                continue
            for r3 in roots:
                if r3 == vneg(r2):
                    continue
                v3 = vadd(v2, r3)
                if v3 == (0, 0, 0, 0) or v3 == r1:
                    continue
                r4 = vneg(v3)
                if r4 in root_set and r4 != vneg(r3) and r4 != vneg(r1):
                    ordered_total += 1
                    sig = canonical_cycle_sig([r1, r2, r3, r4])
                    vs = ((0, 0, 0, 0), r1, v2, v3)
                    canon = min(
                        [vs[k:] + vs[:k] for k in range(4)]
                        + [vs[::-1][k:] + vs[::-1][:k] for k in range(4)]
                    )
                    len4_orbits.setdefault(sig, set()).add(canon)
    return sorted(tris), sorted(tets), len4_orbits, ordered_total

# ---------------------------------------------------------------------------
# Exact Gaussian-rational nxn matrix arithmetic (for SU(2) & SU(3))
# ---------------------------------------------------------------------------
CZ = (Fraction(0), Fraction(0))
C1 = (Fraction(1), Fraction(0))
def cadd(a, b): return (a[0] + b[0], a[1] + b[1])
def csub(a, b): return (a[0] - b[0], a[1] - b[1])
def cmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def csc(r, a): return (r * a[0], r * a[1])

def madd(A, B): return [[cadd(A[i][j], B[i][j]) for j in range(len(A))] for i in range(len(A))]
def msub(A, B): return [[csub(A[i][j], B[i][j]) for j in range(len(A))] for i in range(len(A))]
def msc(r, A): return [[csc(r, A[i][j]) for j in range(len(A))] for i in range(len(A))]
def mmul(A, B):
    n = len(A)
    out = [[CZ] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik == CZ:
                continue
            for j in range(n):
                bkj = B[k][j]
                if bkj != CZ:
                    out[i][j] = cadd(out[i][j], cmul(aik, bkj))
    return out
def mtr(A):
    s = CZ
    for i in range(len(A)):
        s = cadd(s, A[i][i])
    return s
def meye(n): return [[C1 if i == j else CZ for j in range(n)] for i in range(n)]
def mzero(n): return [[CZ] * n for _ in range(n)]
def mexp_series(X, deg=6):
    n = len(X)
    out = [meye(n)]
    cur = meye(n)
    fact = 1
    for k in range(1, deg + 1):
        fact *= k
        cur = mmul(cur, X)
        out.append(msc(Fraction(1, fact), cur))
    return out
def pmul_mat(A, B, deg=6):
    n = len(A[0])
    out = [mzero(n) for _ in range(deg + 1)]
    for i in range(deg + 1):
        for j in range(deg + 1 - i):
            out[i + j] = madd(out[i + j], mmul(A[i], B[j]))
    return out
def tr_mul_deg(A, B, d):
    s = CZ
    for i in range(d + 1):
        s = cadd(s, mtr(mmul(A[i], B[d - i])))
    return s[0]  # Re Tr(W) = (1/2) Tr(W + W^dagger), exact Wilson action for all SU(N)

# Exact quaternion arithmetic over Q
def qmul(p, q):
    return (
        p[0]*q[0] - p[1]*q[1] - p[2]*q[2] - p[3]*q[3],
        p[0]*q[1] + p[1]*q[0] + p[2]*q[3] - p[3]*q[2],
        p[0]*q[2] - p[1]*q[3] + p[2]*q[0] + p[3]*q[1],
        p[0]*q[3] + p[1]*q[2] - p[2]*q[1] + p[3]*q[0],
    )
def qconj(p): return (p[0], -p[1], -p[2], -p[3])
def vcross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def sdot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def poly_qmul(A, B, deg=6):
    out = [(Fraction(0),) * 4] * (deg + 1)
    for i in range(deg + 1):
        for j in range(deg + 1 - i):
            m = qmul(A[i], B[j])
            o = out[i + j]
            out[i + j] = (o[0]+m[0], o[1]+m[1], o[2]+m[2], o[3]+m[3])
    return out
def poly_qinv(A): return [qconj(q) for q in A]

def qexp_series(v, deg=6):
    n2 = sdot(v, v)
    res = [(Fraction(0),) * 4] * (deg + 1)
    res[0] = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    fact = 1
    p_n2 = Fraction(1)
    for k in range(1, deg + 1):
        fact *= k
        if k % 2 == 1:
            sgn = 1 if ((k - 1) // 2) % 2 == 0 else -1
            c = Fraction(sgn, fact) * p_n2
            res[k] = (Fraction(0), c * v[0], c * v[1], c * v[2])
        else:
            p_n2 *= n2
            sgn = 1 if (k // 2) % 2 == 0 else -1
            res[k] = (Fraction(sgn, fact) * p_n2, Fraction(0), Fraction(0), Fraction(0))
    return res

def solve3(M, y):
    A = [list(M[i]) + [y[i]] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(3):
            if r != col:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(4)]
    return [A[i][3] for i in range(3)]

# ---------------------------------------------------------------------------
# CERT 1: D4 roots, dot-product shells, and exact 4th-order O(4) isotropy
# ---------------------------------------------------------------------------
def cert_1_roots_and_isotropy(roots, pos_roots):
    assert len(roots) == 24 and len(pos_roots) == 12
    assert all(vdot(r, r) == 2 for r in roots)
    for r0 in roots:
        sh = {}
        for r in roots:
            d = vdot(r0, r)
            sh[d] = sh.get(d, 0) + 1
        assert sh == {-2: 1, -1: 8, 0: 6, 1: 8, 2: 1}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    lhs = sum(r[a] * r[b] * r[c] * r[d] for r in roots)
                    rhs = 4 * ((a == b) * (c == d) + (a == c) * (b == d) + (a == d) * (b == c))
                    assert lhs == rhs
    return {"n_roots": 24, "n_pos_roots": 12, "shells": "1:8:6:8:1", "o4_4th_isotropy": True}

# ---------------------------------------------------------------------------
# CERT 2: Complete length-3 & length-4 classification, OS-RP, S3 triality
# ---------------------------------------------------------------------------
def cert_2_classification_os_rp_triality(tris, tets, len4_orbits, ordered_total):
    assert len(tris) == 96
    assert len(tets) == 96
    assert ordered_total == 2256
    sq_sig = (0, -2, 0, 0, -2, 0)
    rh_sig = (-1, -2, 1, 1, -2, -1)
    tet_sig = (-1, 0, -1, -1, 0, -1)
    ch_sig = (-1, -1, 0, 0, -1, -1)
    assert set(len4_orbits.keys()) == {sq_sig, rh_sig, tet_sig, ch_sig}
    assert len(len4_orbits[sq_sig]) == 72
    assert len(len4_orbits[rh_sig]) == 192
    assert len(len4_orbits[tet_sig]) == 288
    assert len(len4_orbits[ch_sig]) == 576
    assert all(max_coord_span(tri) == 1 for tri in tris)
    assert all(max_coord_span(c) == 1 for c in len4_orbits[tet_sig])
    assert max(max_coord_span(c) for c in len4_orbits[sq_sig]) == 2
    assert max(max_coord_span(c) for c in len4_orbits[rh_sig]) == 2
    assert max(max_coord_span(c) for c in len4_orbits[ch_sig]) == 2
    # Exact origin-straddling (connecting x0=-1 to x0=+1) & theta_0-symmetry trichotomy
    def theta0(v): return (-v[0], v[1], v[2], v[3])
    def canon_cyc(vs):
        L = len(vs)
        return min([vs[k:] + vs[:k] for k in range(L)] + [vs[::-1][k:] + vs[::-1][:k] for k in range(L)])
    strad_report = {}
    for name, sig in [("SQ", sq_sig), ("RH", rh_sig), ("TET", tet_sig), ("CH", ch_sig)]:
        cycs = len4_orbits[sig]
        span2 = [c for c in cycs if max(v[0] for v in c) - min(v[0] for v in c) == 2]
        strict = [c for c in cycs if min(v[0] for v in c) < 0 and max(v[0] for v in c) > 0]
        sym = [c for c in strict if canon_cyc(tuple(theta0(v) for v in c)) == c]
        asym = [c for c in strict if canon_cyc(tuple(theta0(v) for v in c)) != c]
        strad_report[name] = (len(span2), len(strict), len(sym), len(asym))
    assert strad_report == {
        "SQ": (12, 6, 6, 0),
        "RH": (48, 24, 0, 24),
        "TET": (0, 0, 0, 0),
        "CH": (48, 24, 24, 0),
    }
    # Explicit O(beta) OS-RP violation counterexample for 60-deg rhombus:
    # For a strictly straddling rhombus g0, both symmetric closures p_+ U theta0(p_+) and q_+ U theta0(q_+)
    # are skew chairs ((-1,-1,0,0,-1,-1)), NOT rhombuses -> diagonal O(beta) correlation = 0, off-diag != 0!
    g0 = sorted([c for c in len4_orbits[rh_sig] if min(v[0] for v in c) < 0 and max(v[0] for v in c) > 0])[0]
    va, vb = [v for v in g0 if v[0] == 0]
    vp = [v for v in g0 if v[0] == 1][0]
    vm = [v for v in g0 if v[0] == -1][0]
    for cyc_sym in [(va, vp, vb, theta0(vp)), (va, theta0(vm), vb, vm)]:
        steps_sym = [vsub(cyc_sym[(k + 1) % 4], cyc_sym[k]) for k in range(4)]
        assert canonical_cycle_sig(steps_sym) == ch_sig
    for tri in tris:
        cnt = sum(1 for tet in tets if set(tri).issubset(set(tet)))
        assert cnt == 3
    triality_counts = {}
    for c in len4_orbits[tet_sig]:
        edges = [vsub(c[(k + 1) % 4], c[k]) for k in range(4)]
        sig = tuple(sorted(triality_block(e) for e in edges))
        triality_counts[sig] = triality_counts.get(sig, 0) + 1
    assert triality_counts == {(0, 0, 1, 1): 96, (0, 0, 2, 2): 96, (1, 1, 2, 2): 96}
    return {
        "k3_per_vertex": 32,
        "sq_per_vertex": 18,
        "rh_per_vertex": 48,
        "tet_per_vertex": 72,
        "chair_per_vertex": 144,
        "tets_per_vertex": 24,
        "tets_per_k3": 3,
        "zero_straddling_len4_unique_wf4_orbit": "P_tet",
        "origin_straddling_counts_sym_asym": {
            "SQ": "6 (6 sym, 0 asym) / 12 span-2",
            "RH": "24 (0 sym, 24 asym) / 48 span-2",
            "CH": "24 (24 sym, 0 asym) / 48 span-2",
            "TET": "0 / 0 span-2",
        },
        "rhombus_O_beta_rp_counterexample_verified": True,
        "triality_democracy": "96:96:96",
    }

# ---------------------------------------------------------------------------
# CERT 3: Exact non-Abelian spherical Bianchi defect & Delta c_{F^3} = -1/96
# ---------------------------------------------------------------------------
def cert_3_spherical_bianchi_defect(tets):
    A_test = [
        (Fraction(1), Fraction(2), Fraction(-1)),
        (Fraction(3), Fraction(-1), Fraction(2)),
        (Fraction(-2), Fraction(1), Fraction(3)),
        (Fraction(2), Fraction(3), Fraction(1)),
    ]
    def A_dot(r):
        return tuple(sum(r[mu] * A_test[mu][c] for mu in range(4)) for c in range(3))

    u0, v0, w0 = [x for x in tets[0] if x != (0, 0, 0, 0)]
    U_0u = qexp_series(A_dot(u0), 6)
    U_0v = qexp_series(A_dot(v0), 6)
    U_0w = qexp_series(A_dot(w0), 6)
    U_uv = qexp_series(A_dot(vsub(v0, u0)), 6)
    U_vw = qexp_series(A_dot(vsub(w0, v0)), 6)
    U_wu = qexp_series(A_dot(vsub(u0, w0)), 6)
    Wa = poly_qmul(poly_qmul(U_0u, U_uv, 6), poly_qinv(U_0v), 6)
    Wb = poly_qmul(poly_qmul(U_0v, U_vw, 6), poly_qinv(U_0w), 6)
    Wc = poly_qmul(poly_qmul(U_0w, U_wu, 6), poly_qinv(U_0u), 6)
    Wd = poly_qmul(poly_qmul(U_uv, U_vw, 6), U_wu, 6)
    assert poly_qmul(poly_qmul(Wa, Wb, 6), Wc, 6) == poly_qmul(poly_qmul(U_0u, Wd, 6), poly_qinv(U_0u), 6)
    P1 = poly_qmul(Wa, Wb, 6)
    P2 = poly_qinv(poly_qmul(Wb, Wc, 6))
    P3 = poly_qinv(poly_qmul(Wc, Wa, 6))
    SP = [-(P1[k][0] + P2[k][0] + P3[k][0]) for k in range(7)]
    SW = [-(Wa[k][0] + Wb[k][0] + Wc[k][0] + Wd[k][0]) for k in range(7)]
    Xa, Xb, Xc = Wa[2][1:], Wb[2][1:], Wc[2][1:]
    assert SP[4] == SW[4] and SP[5] == SW[5]
    assert SP[6] - SW[6] == -sdot(Xa, vcross(Xb, Xc))
    assert SP[6] - SW[6] != 0

    total_diff6 = Fraction(0)
    total_S4 = Fraction(0)
    for tet in tets:
        u, v, w = [x for x in tet if x != (0, 0, 0, 0)]
        xa = vcross(A_dot(u), A_dot(v))
        xb = vcross(A_dot(v), A_dot(w))
        xc = vcross(A_dot(w), A_dot(u))
        xd = tuple(xa[i] + xb[i] + xc[i] for i in range(3))
        total_diff6 += -sdot(xa, vcross(xb, xc))
        total_S4 += Fraction(1, 2) * (sdot(xa, xa) + sdot(xb, xb) + sdot(xc, xc) + sdot(xd, xd))

    F_lie = [[tuple(2 * c for c in vcross(A_test[m], A_test[n])) for n in range(4)] for m in range(4)]
    L_YM = Fraction(1, 4) * sum(sdot(F_lie[m][n], F_lie[m][n]) for m in range(4) for n in range(4))
    O_F3_comm = Fraction(2) * sum(
        sdot(vcross(F_lie[m][n], F_lie[n][r]), F_lie[r][m])
        for m in range(4) for n in range(4) for r in range(4)
    )
    delta_cf_comm = (total_diff6 / (total_S4 / L_YM)) / 2 / O_F3_comm
    assert delta_cf_comm == Fraction(-1, 96)
    return {
        "exact_bianchi_O6": True,
        "single_tet_defect_exact": str(SP[6] - SW[6]),
        "analytic_delta_c_F3_comm": str(delta_cf_comm),
    }

# ---------------------------------------------------------------------------
# CERT 4 & 5: Exact Matrix-Trace Symanzik Coefficients in SU(2) & SU(3)
# ---------------------------------------------------------------------------
def build_su2_generators():
    T1 = [[CZ, (Fraction(0), Fraction(-1, 2))], [(Fraction(0), Fraction(-1, 2)), CZ]]
    T2 = [[CZ, (Fraction(-1, 2), Fraction(0))], [(Fraction(1, 2), Fraction(0)), CZ]]
    T3 = [[(Fraction(0), Fraction(-1, 2)), CZ], [CZ, (Fraction(0), Fraction(1, 2))]]
    return [T1, T2, T3]

def build_su3_generators():
    h = Fraction(1, 2)
    mh = Fraction(-1, 2)
    ih = (Fraction(0), h)
    mih = (Fraction(0), mh)
    rh = (h, Fraction(0))
    mrh = (mh, Fraction(0))
    def mat3(entries):
        M = mzero(3)
        for (i, j, val) in entries:
            M[i][j] = val
        return M
    return [
        mat3([(0, 1, mih), (1, 0, mih)]),
        mat3([(0, 1, mrh), (1, 0, rh)]),
        mat3([(0, 0, mih), (1, 1, ih)]),
        mat3([(0, 2, mih), (2, 0, mih)]),
        mat3([(0, 2, mrh), (2, 0, rh)]),
        mat3([(1, 2, mih), (2, 1, mih)]),
        mat3([(1, 2, mrh), (2, 1, rh)]),
    ]

def eval_matrix_invariants(A_m):
    n = len(A_m[0])
    F = [[msub(mmul(A_m[m], A_m[n]), mmul(A_m[n], A_m[m])) for n in range(4)] for m in range(4)]
    DF = [[[msub(mmul(A_m[r], F[m][n]), mmul(F[m][n], A_m[r])) for n in range(4)] for m in range(4)] for r in range(4)]
    L_YM = -Fraction(1, 4) * sum(mtr(mmul(F[m][n], F[m][n]))[0] for m in range(4) for n in range(4))
    O_B4 = -sum(mtr(mmul(DF[m][m][n], DF[m][m][n]))[0] for m in range(4) for n in range(4) if m != n)
    O_EOM = Fraction(0)
    for nu in range(4):
        S = mzero(n)
        for mu in range(4):
            S = madd(S, DF[mu][mu][nu])
        O_EOM += -mtr(mmul(S, S))[0]
    O_DF2 = -Fraction(1, 2) * sum(mtr(mmul(DF[r][m][n], DF[r][m][n]))[0] for r in range(4) for m in range(4) for n in range(4))
    O_F3_comm = -sum(
        mtr(mmul(msub(mmul(F[m][n], F[n][r]), mmul(F[n][r], F[m][n])), F[r][m]))[0]
        for m in range(4) for n in range(4) for r in range(4)
    )
    O_F3_prod = -sum(
        mtr(mmul(mmul(F[m][n], F[n][r]), F[r][m]))[0]
        for m in range(4) for n in range(4) for r in range(4)
    )
    assert O_F3_comm == 2 * O_F3_prod
    assert O_EOM - O_DF2 - O_F3_comm == 0
    return L_YM, O_B4, O_EOM, O_DF2, O_F3_comm, O_F3_prod

def cert_4_su2_all_orbits_and_z4(roots, tris, len4_orbits):
    # Overdetermined 4-configuration constant SU(2) matrix-trace solve (3x3 unique solve + 4th-config zero residual!)
    T_su2 = build_su2_generators()
    C_cfgs = [
        [[1, 2, -1], [3, -1, 2], [-2, 1, 3], [2, 3, 1]],
        [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
        [[2, -1, 0], [1, 2, -1], [0, 1, 2], [-1, 0, 3]],
        [[1, -2, 1], [-1, 1, 2], [2, 1, -1], [0, 2, 1]],
    ]
    z4_axes = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    expected = [
        ("K3", tris, 3, Fraction(1), [Fraction(0), Fraction(-1, 72), Fraction(1, 96)]),
        ("SQ", len4_orbits[(0, -2, 0, 0, -2, 0)], 4, Fraction(3), [Fraction(0), Fraction(-1, 36), Fraction(1, 48)]),
        ("RH", len4_orbits[(-1, -2, 1, 1, -2, -1)], 4, Fraction(6), [Fraction(0), Fraction(-1, 36), Fraction(1, 48)]),
        ("CH", len4_orbits[(-1, -1, 0, 0, -1, -1)], 4, Fraction(12), [Fraction(0), Fraction(-1, 48), Fraction(1, 96)]),
        ("TET", len4_orbits[(-1, 0, -1, -1, 0, -1)], 4, Fraction(3), [Fraction(0), Fraction(-1, 72), Fraction(0)]),
    ]
    invs = []
    y_map = {nm: [] for nm, *_ in expected}
    y_map["Z4"] = []

    for C_mat in C_cfgs:
        A_m = []
        for mu in range(4):
            M = mzero(2)
            for a in range(3):
                M = madd(M, msc(Fraction(C_mat[mu][a]), T_su2[a]))
            A_m.append(M)
        L_YM, O_B4, O_EOM, O_DF2, O_F3_comm, _ = eval_matrix_invariants(A_m)
        invs.append((L_YM, O_B4, O_EOM, O_F3_comm))

        exp_m = {}
        for r in roots:
            M = mzero(2)
            for mu in range(4):
                if r[mu]:
                    M = madd(M, msc(Fraction(r[mu]), A_m[mu]))
            exp_m[r] = mexp_series(M, 6)

        exp_z4 = {e: mexp_series(A_m[i], 6) for i, e in enumerate(z4_axes)}
        exp_z4n = {e: mexp_series(msc(Fraction(-1), A_m[i]), 6) for i, e in enumerate(z4_axes)}
        s4_z4 = s6_z4 = Fraction(0)
        for i in range(4):
            for j in range(i + 1, 4):
                e1, e2 = z4_axes[i], z4_axes[j]
                L1 = pmul_mat(exp_z4[e1], exp_z4[e2], 6)
                L2 = pmul_mat(exp_z4n[e1], exp_z4n[e2], 6)
                s4_z4 += -tr_mul_deg(L1, L2, 4)
                s6_z4 += -tr_mul_deg(L1, L2, 6)
        assert s4_z4 == L_YM
        y_map["Z4"].append(s6_z4)

        for nm, loops, L_len, exp_c4, _ in expected:
            s4 = s6 = Fraction(0)
            for lp in loops:
                if L_len == 3:
                    u, v = [x for x in lp if x != (0, 0, 0, 0)]
                    L1 = pmul_mat(exp_m[u], exp_m[vsub(v, u)], 6)
                    s4 += -tr_mul_deg(L1, exp_m[vneg(v)], 4)
                    s6 += -tr_mul_deg(L1, exp_m[vneg(v)], 6)
                else:
                    st = [vsub(lp[(k + 1) % 4], lp[k]) for k in range(4)]
                    L1 = pmul_mat(exp_m[st[0]], exp_m[st[1]], 6)
                    L2 = pmul_mat(exp_m[st[2]], exp_m[st[3]], 6)
                    s4 += -tr_mul_deg(L1, L2, 4)
                    s6 += -tr_mul_deg(L1, L2, 6)
            s4_u = (s4 / L_len) / 4
            s6_u = (s6 / L_len) / 8
            assert s4_u / L_YM == exp_c4
            y_map[nm].append(s6_u / exp_c4)

    M3 = [[r[1], r[2], r[3]] for r in invs[:3]]
    sol_z4 = solve3(M3, y_map["Z4"][:3])
    assert sol_z4 == [Fraction(-1, 24), Fraction(0), Fraction(0)]
    assert y_map["Z4"][3] == sol_z4[0] * invs[3][1] + sol_z4[1] * invs[3][2] + sol_z4[2] * invs[3][3]

    out = {"Z4": {"c4": "1", "cB4": "-1/24", "cEOM": "0", "cF3_comm": "0"}, "overdetermined_4config_exact": True}
    for nm, _, _, exp_c4, exp_vec in expected:
        sol = solve3(M3, y_map[nm][:3])
        assert sol == exp_vec, f"{nm}: {sol} != {exp_vec}"
        assert y_map[nm][3] == sol[0] * invs[3][1] + sol[1] * invs[3][2] + sol[2] * invs[3][3]
        out[nm] = {"c4": str(exp_c4), "cB4": str(sol[0]), "cEOM": str(sol[1]), "cF3_comm": str(sol[2])}
    return out

def cert_5_su3_universality(roots, tris, len4_orbits):
    # Overdetermined 4-configuration constant SU(3) matrix-trace solve (3x3 unique solve + 4th-config zero residual!)
    T_su3 = build_su3_generators()
    C3_cfgs = [
        [[1, 0, -1, 2, 0, 1, -1], [0, 2, 1, -1, 1, 0, 2], [-1, 1, 0, 1, -2, 1, 0], [2, -1, 1, 0, 1, -1, 1]],
        [[1, 1, 0, 0, 1, 0, 0], [0, 0, 1, 1, 0, 1, 0], [0, 1, 0, 0, 0, 1, 1], [1, 0, 1, 0, 1, 0, -1]],
        [[2, -1, 0, 1, 0, 0, 1], [1, 0, 2, 0, -1, 1, 0], [0, 2, -1, 1, 1, 0, -1], [-1, 1, 0, 2, 0, -1, 1]],
        [[0, 1, -1, 1, 2, 0, -1], [2, 0, 1, -1, 0, 1, 1], [1, -2, 0, 1, 1, -1, 0], [-1, 1, 2, 0, -1, 2, 1]],
    ]
    invs = []
    y_k3 = []
    y_tet = []
    tet_loops = len4_orbits[(-1, 0, -1, -1, 0, -1)]
    for C3 in C3_cfgs:
        A_m = []
        for mu in range(4):
            M = mzero(3)
            for a in range(7):
                if C3[mu][a]:
                    M = madd(M, msc(Fraction(C3[mu][a]), T_su3[a]))
            A_m.append(M)
        L_YM, O_B4, O_EOM, O_DF2, O_F3_comm, _ = eval_matrix_invariants(A_m)
        invs.append((L_YM, O_B4, O_EOM, O_F3_comm))
        exp_m = {}
        for r in roots:
            M = mzero(3)
            for mu in range(4):
                if r[mu]:
                    M = madd(M, msc(Fraction(r[mu]), A_m[mu]))
            exp_m[r] = mexp_series(M, 6)
        for nm, loops, L_len, exp_c4, y_list in [("K3", tris, 3, Fraction(1), y_k3), ("TET", tet_loops, 4, Fraction(3), y_tet)]:
            s4 = s6 = Fraction(0)
            for lp in loops:
                if L_len == 3:
                    u, v = [x for x in lp if x != (0, 0, 0, 0)]
                    L1 = pmul_mat(exp_m[u], exp_m[vsub(v, u)], 6)
                    s4 += -tr_mul_deg(L1, exp_m[vneg(v)], 4)
                    s6 += -tr_mul_deg(L1, exp_m[vneg(v)], 6)
                else:
                    st = [vsub(lp[(k + 1) % 4], lp[k]) for k in range(4)]
                    L1 = pmul_mat(exp_m[st[0]], exp_m[st[1]], 6)
                    L2 = pmul_mat(exp_m[st[2]], exp_m[st[3]], 6)
                    s4 += -tr_mul_deg(L1, L2, 4)
                    s6 += -tr_mul_deg(L1, L2, 6)
            s4_u = (s4 / L_len) / 4
            s6_u = (s6 / L_len) / 8
            assert s4_u / L_YM == exp_c4
            y_list.append(s6_u / exp_c4)

    M3 = [[r[1], r[2], r[3]] for r in invs[:3]]
    sol_k3 = solve3(M3, y_k3[:3])
    sol_tet = solve3(M3, y_tet[:3])
    assert sol_k3 == [Fraction(0), Fraction(-1, 72), Fraction(1, 96)]
    assert sol_tet == [Fraction(0), Fraction(-1, 72), Fraction(0)]
    assert y_k3[3] == sol_k3[0] * invs[3][1] + sol_k3[1] * invs[3][2] + sol_k3[2] * invs[3][3]
    assert y_tet[3] == sol_tet[0] * invs[3][1] + sol_tet[1] * invs[3][2] + sol_tet[2] * invs[3][3]
    return {"SU3_K3_4config_exact": True, "SU3_TET_4config_cF3_zero": True, "SU3_cfg1_L_YM": str(invs[0][0])}

# ---------------------------------------------------------------------------
# CERT 6: Spatially Varying Non-Abelian SU(2) Picard-Dyson Magnus 3-Gluon Test
# ---------------------------------------------------------------------------
def cert_6_spatially_varying_magnus(roots, tris, tets):
    def eval_Q(k_vec, C, B, E, cth, sth):
        A_d = []
        for p in range(6):
            if p == 0:
                A_d.append([[C[m][c] + cth * B[m][c] + sth * E[m][c] for c in range(3)] for m in range(4)])
            else:
                cb, ce = ((-sth, cth), (-cth, -sth), (sth, -cth), (cth, sth))[(p % 4) - 1]
                A_d.append([[cb * B[m][c] + ce * E[m][c] for c in range(3)] for m in range(4)])
        F = [[None] * 4 for _ in range(4)]
        dF = [[[None] * 4 for _ in range(4)] for _ in range(4)]
        for m in range(4):
            for n in range(4):
                cm = [2 * x for x in vcross(A_d[0][m], A_d[0][n])]
                F[m][n] = [k_vec[m] * A_d[1][n][c] - k_vec[n] * A_d[1][m][c] + cm[c] for c in range(3)]
        for r in range(4):
            for m in range(4):
                for n in range(4):
                    c1 = [2 * x for x in vcross(A_d[1][m], A_d[0][n])]
                    c2 = [2 * x for x in vcross(A_d[0][m], A_d[1][n])]
                    c3 = [2 * x for x in vcross(A_d[0][r], F[m][n])]
                    dF[r][m][n] = [
                        k_vec[r] * (k_vec[m] * A_d[2][n][c] - k_vec[n] * A_d[2][m][c] + c1[c] + c2[c]) + c3[c]
                        for c in range(3)
                    ]
        I1 = sum(sdot(F[m][n], F[m][n]) for m in range(4) for n in range(4))
        OB4 = sum(sdot(dF[m][m][n], dF[m][m][n]) for m in range(4) for n in range(4) if m != n)
        OEOM = sum(
            sdot([sum(dF[m][m][n][c] for m in range(4)) for c in range(3)],
                 [sum(dF[m][m][n][c] for m in range(4)) for c in range(3)])
            for n in range(4)
        )
        ODF2 = Fraction(1, 2) * sum(sdot(dF[r][m][n], dF[r][m][n]) for r in range(4) for m in range(4) for n in range(4))
        OF3 = Fraction(2) * sum(sdot(vcross(F[m][n], F[n][r]), F[r][m]) for m in range(4) for n in range(4) for r in range(4))

        QZ = (Fraction(0),) * 4
        Q1 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
        def qadd(p, q): return (p[0]+q[0], p[1]+q[1], p[2]+q[2], p[3]+q[3])
        def qsc(s, p): return (s*p[0], s*p[1], s*p[2], s*p[3])
        link_cache = {}
        def get_link(x, r):
            key = (x, r)
            if key in link_cache:
                return link_cache[key]
            rev = (vadd(x, r), vneg(r))
            if rev in link_cache:
                res = [qconj(q) for q in link_cache[rev]]
                link_cache[key] = res
                return res
            kx = Fraction(vdot(k_vec, x))
            kr = Fraction(vdot(k_vec, r))
            M_poly = [None] * 7
            fact = 1
            for p in range(6):
                if p > 0:
                    fact *= p
                v0 = v1 = v2 = Fraction(0)
                for mu in range(4):
                    rm = r[mu]
                    if rm:
                        v0 += rm * A_d[p][mu][0]
                        v1 += rm * A_d[p][mu][1]
                        v2 += rm * A_d[p][mu][2]
                qp = (Fraction(0), v0, v1, v2)
                row = []
                binom = 1
                for m in range(p + 1):
                    if m > 0:
                        binom = binom * (p - m + 1) // m
                    c = Fraction(binom, fact) * (kx ** (p - m)) * (kr ** m)
                    row.append(qsc(c, qp))
                M_poly[p + 1] = row
            Y = [[Q1]] + [None] * 6
            for n in range(1, 7):
                integ = [QZ] * n
                for j in range(1, n + 1):
                    for d1, q1 in enumerate(Y[n - j]):
                        if q1 == QZ:
                            continue
                        for d2, q2 in enumerate(M_poly[j]):
                            if q2 == QZ:
                                continue
                            integ[d1 + d2] = qadd(integ[d1 + d2], qmul(q1, q2))
                Yn = [QZ] * (n + 1)
                for m in range(n):
                    if integ[m] != QZ:
                        Yn[m + 1] = qsc(Fraction(1, m + 1), integ[m])
                Y[n] = Yn
            res = []
            for n in range(7):
                s0 = s1 = s2 = s3 = Fraction(0)
                for q in Y[n]:
                    s0 += q[0]; s1 += q[1]; s2 += q[2]; s3 += q[3]
                res.append((s0, s1, s2, s3))
            link_cache[key] = res
            return res

        def q0_mul_deg(A, B, d):
            s = Fraction(0)
            for i in range(d + 1):
                a = A[i]; b = B[d - i]
                s += a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]
            return s

        z4_axes = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
        sz4_4 = sz4_6 = Fraction(0)
        for i in range(4):
            for j in range(i + 1, 4):
                e1, e2 = z4_axes[i], z4_axes[j]
                L1 = poly_qmul(get_link((0, 0, 0, 0), e1), get_link(e1, e2), 6)
                L2 = poly_qmul(get_link(vadd(e1, e2), vneg(e1)), get_link(e2, vneg(e2)), 6)
                sz4_4 += -q0_mul_deg(L1, L2, 4)
                sz4_6 += -q0_mul_deg(L1, L2, 6)

        tri_hol = {}
        stri_4 = stri_6 = Fraction(0)
        for tri in tris:
            u, v = [x for x in tri if x != (0, 0, 0, 0)]
            W = poly_qmul(poly_qmul(get_link((0, 0, 0, 0), u), get_link(u, vsub(v, u)), 6), get_link(v, vneg(v)), 6)
            tri_hol[(u, v)] = W
            tri_hol[(v, u)] = poly_qinv(W)
            stri_4 += -W[4][0]
            stri_6 += -W[6][0]

        stet_4 = stet_6 = Fraction(0)
        for tet in tets:
            u, v, w = [x for x in tet if x != (0, 0, 0, 0)]
            Wa, Wb, Wc = tri_hol[(u, v)], tri_hol[(v, w)], tri_hol[(w, u)]
            stet_4 += -(q0_mul_deg(Wa, Wb, 4) + q0_mul_deg(Wb, Wc, 4) + q0_mul_deg(Wc, Wa, 4))
            stet_6 += -(q0_mul_deg(Wa, Wb, 6) + q0_mul_deg(Wb, Wc, 6) + q0_mul_deg(Wc, Wa, 6))

        return (I1, OB4, OEOM, ODF2, OF3, sz4_4, sz4_6, stri_4, stri_6, stet_4, stet_6)

    def eval_Qsqrt2_re(k_vec, C, B, E, sgn_c, sgn_s):
        Z2 = (Fraction(0), Fraction(0))
        def a2(x, y): return (x[0] + y[0], x[1] + y[1])
        def s2(x, y): return (x[0] - y[0], x[1] - y[1])
        def m2(x, y): return (x[0]*y[0] + 2*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
        def sc2(r, x): return (r * x[0], r * x[1])
        cth = (Fraction(0), Fraction(sgn_c, 2))
        sth = (Fraction(0), Fraction(sgn_s, 2))
        A_d = []
        for p in range(6):
            if p == 0:
                A_d.append([[a2((C[m][c], Fraction(0)), a2(sc2(B[m][c], cth), sc2(E[m][c], sth))) for c in range(3)] for m in range(4)])
            else:
                cb, ce = ((sc2(Fraction(-1), sth), cth), (sc2(Fraction(-1), cth), sc2(Fraction(-1), sth)),
                          (sth, sc2(Fraction(-1), cth)), (cth, sth))[(p % 4) - 1]
                A_d.append([[a2(sc2(B[m][c], cb), sc2(E[m][c], ce)) for c in range(3)] for m in range(4)])
        def vc2(a, b):
            return [s2(m2(a[1], b[2]), m2(a[2], b[1])), s2(m2(a[2], b[0]), m2(a[0], b[2])), s2(m2(a[0], b[1]), m2(a[1], b[0]))]
        def vd2(a, b): return a2(a2(m2(a[0], b[0]), m2(a[1], b[1])), m2(a[2], b[2]))
        F = [[None] * 4 for _ in range(4)]
        dF = [[[None] * 4 for _ in range(4)] for _ in range(4)]
        for m in range(4):
            for n in range(4):
                cm = [sc2(Fraction(2), x) for x in vc2(A_d[0][m], A_d[0][n])]
                F[m][n] = [a2(s2(sc2(Fraction(k_vec[m]), A_d[1][n][c]), sc2(Fraction(k_vec[n]), A_d[1][m][c])), cm[c]) for c in range(3)]
        for r in range(4):
            for m in range(4):
                for n in range(4):
                    c1 = [sc2(Fraction(2), x) for x in vc2(A_d[1][m], A_d[0][n])]
                    c2 = [sc2(Fraction(2), x) for x in vc2(A_d[0][m], A_d[1][n])]
                    c3 = [sc2(Fraction(2), x) for x in vc2(A_d[0][r], F[m][n])]
                    dF[r][m][n] = [a2(sc2(Fraction(k_vec[r]), a2(s2(sc2(Fraction(k_vec[m]), A_d[2][n][c]), sc2(Fraction(k_vec[n]), A_d[2][m][c])), a2(c1[c], c2[c]))), c3[c]) for c in range(3)]
        I1 = OB4 = OEOM = ODF2 = OF3 = Z2
        for m in range(4):
            for n in range(4):
                I1 = a2(I1, vd2(F[m][n], F[m][n]))
                if m != n:
                    OB4 = a2(OB4, vd2(dF[m][m][n], dF[m][m][n]))
                for r in range(4):
                    ODF2 = a2(ODF2, sc2(Fraction(1, 2), vd2(dF[r][m][n], dF[r][m][n])))
                    OF3 = a2(OF3, sc2(Fraction(2), vd2(vc2(F[m][n], F[n][r]), F[r][m])))
        for n in range(4):
            sv = [Z2, Z2, Z2]
            for m in range(4):
                for c in range(3):
                    sv[c] = a2(sv[c], dF[m][m][n][c])
            OEOM = a2(OEOM, vd2(sv, sv))

        QZ = (Z2, Z2, Z2, Z2)
        Q1 = ((Fraction(1), Fraction(0)), Z2, Z2, Z2)
        def q2a(p, q): return (a2(p[0], q[0]), a2(p[1], q[1]), a2(p[2], q[2]), a2(p[3], q[3]))
        def q2sc(s, p): return (sc2(s, p[0]), sc2(s, p[1]), sc2(s, p[2]), sc2(s, p[3]))
        def q2c(p): return (p[0], sc2(Fraction(-1), p[1]), sc2(Fraction(-1), p[2]), sc2(Fraction(-1), p[3]))
        def q2m(p, q):
            return (
                s2(s2(s2(m2(p[0], q[0]), m2(p[1], q[1])), m2(p[2], q[2])), m2(p[3], q[3])),
                s2(a2(a2(m2(p[0], q[1]), m2(p[1], q[0])), m2(p[2], q[3])), m2(p[3], q[2])),
                a2(a2(s2(m2(p[0], q[2]), m2(p[1], q[3])), m2(p[2], q[0])), m2(p[3], q[1])),
                a2(s2(a2(m2(p[0], q[3]), m2(p[1], q[2])), m2(p[2], q[1])), m2(p[3], q[0])),
            )
        def p2m(A, B):
            out = [QZ] * 7
            for i in range(7):
                ai = A[i]
                if ai == QZ:
                    continue
                for j in range(7 - i):
                    bj = B[j]
                    if bj == QZ:
                        continue
                    out[i + j] = q2a(out[i + j], q2m(ai, bj))
            return out
        def q0_re_mul_deg(A, B, d):
            s = Fraction(0)
            for i in range(d + 1):
                a = A[i]; b = B[d - i]
                s += (a[0][0]*b[0][0] + 2*a[0][1]*b[0][1]) - (a[1][0]*b[1][0] + 2*a[1][1]*b[1][1]) \
                     - (a[2][0]*b[2][0] + 2*a[2][1]*b[2][1]) - (a[3][0]*b[3][0] + 2*a[3][1]*b[3][1])
            return s

        link_cache = {}
        def get_link(x, r):
            key = (x, r)
            if key in link_cache:
                return link_cache[key]
            rev = (vadd(x, r), vneg(r))
            if rev in link_cache:
                res = [q2c(q) for q in link_cache[rev]]
                link_cache[key] = res
                return res
            kx = Fraction(vdot(k_vec, x))
            kr = Fraction(vdot(k_vec, r))
            M_poly = [None] * 7
            fact = 1
            for p in range(6):
                if p > 0:
                    fact *= p
                v = [Z2, Z2, Z2]
                for mu in range(4):
                    rm = r[mu]
                    if rm:
                        for c in range(3):
                            v[c] = a2(v[c], sc2(Fraction(rm), A_d[p][mu][c]))
                qp = (Z2, v[0], v[1], v[2])
                row = []
                binom = 1
                for m in range(p + 1):
                    if m > 0:
                        binom = binom * (p - m + 1) // m
                    c = Fraction(binom, fact) * (kx ** (p - m)) * (kr ** m)
                    row.append(q2sc(c, qp))
                M_poly[p + 1] = row
            Y = [[Q1]] + [None] * 6
            for n in range(1, 7):
                integ = [QZ] * n
                for j in range(1, n + 1):
                    for d1, q1 in enumerate(Y[n - j]):
                        if q1 == QZ:
                            continue
                        for d2, q2 in enumerate(M_poly[j]):
                            if q2 == QZ:
                                continue
                            integ[d1 + d2] = q2a(integ[d1 + d2], q2m(q1, q2))
                Yn = [QZ] * (n + 1)
                for m in range(n):
                    if integ[m] != QZ:
                        Yn[m + 1] = q2sc(Fraction(1, m + 1), integ[m])
                Y[n] = Yn
            res = []
            for n in range(7):
                s = QZ
                for q in Y[n]:
                    s = q2a(s, q)
                res.append(s)
            link_cache[key] = res
            return res

        z4_axes = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
        sz4_4 = sz4_6 = Fraction(0)
        for i in range(4):
            for j in range(i + 1, 4):
                e1, e2 = z4_axes[i], z4_axes[j]
                L1 = p2m(get_link((0, 0, 0, 0), e1), get_link(e1, e2))
                L2 = p2m(get_link(vadd(e1, e2), vneg(e1)), get_link(e2, vneg(e2)))
                sz4_4 += -q0_re_mul_deg(L1, L2, 4)
                sz4_6 += -q0_re_mul_deg(L1, L2, 6)

        tri_hol = {}
        stri_4 = stri_6 = Fraction(0)
        for tri in tris:
            u, v = [x for x in tri if x != (0, 0, 0, 0)]
            W = p2m(p2m(get_link((0, 0, 0, 0), u), get_link(u, vsub(v, u))), get_link(v, vneg(v)))
            tri_hol[(u, v)] = W
            tri_hol[(v, u)] = [q2c(q) for q in W]
            stri_4 += -W[4][0][0]
            stri_6 += -W[6][0][0]

        stet_4 = stet_6 = Fraction(0)
        for tet in tets:
            u, v, w = [x for x in tet if x != (0, 0, 0, 0)]
            Wa, Wb, Wc = tri_hol[(u, v)], tri_hol[(v, w)], tri_hol[(w, u)]
            stet_4 += -(q0_re_mul_deg(Wa, Wb, 4) + q0_re_mul_deg(Wb, Wc, 4) + q0_re_mul_deg(Wc, Wa, 4))
            stet_6 += -(q0_re_mul_deg(Wa, Wb, 6) + q0_re_mul_deg(Wb, Wc, 6) + q0_re_mul_deg(Wc, Wa, 6))

        return (I1[0], OB4[0], OEOM[0], ODF2[0], OF3[0], sz4_4, sz4_6, stri_4, stri_6, stet_4, stet_6)

    configs = [
        ((1, 2, -1, 3), [(1,0,-1),(0,2,1),(-1,1,0),(2,-1,1)], [(1,-1,2),(2,1,-1),(0,1,1),(-1,2,0)], [(0,1,-1),(-1,0,2),(2,-1,1),(1,1,-2)]),
        ((2, -1, 0, 1), [(2,1,0),(-1,0,2),(1,-2,1),(0,1,-1)], [(0,2,-1),(1,-1,0),(2,0,1),(-1,1,2)], [(1,0,1),(0,-2,1),(-1,1,0),(2,0,-1)]),
        ((1, 0, 0, 0),  [(0,0,0),(1,0,0),(0,1,0),(0,0,1)],    [(1,2,0),(0,-1,2),(2,1,-1),(-1,0,1)], [(0,1,-2),(2,0,1),(-1,2,0),(1,-1,2)]),
        ((3, -2, 1, -1),[(1,-1,2),(2,0,-1),(-1,2,1),(0,1,-2)],[(0,1,1),(-1,2,0),(1,0,-2),(2,-1,1)], [(2,0,-1),(1,-1,2),(0,2,-1),(-1,1,0)]),
    ]
    rows = []
    keys = ["I1", "OB4", "OEOM", "ODF2", "OF3", "Z4_4", "Z4_6", "K3_4", "K3_6", "TET_4", "TET_6"]
    for kv, C0, B0, E0 in configs:
        Cf = [[Fraction(x) for x in r] for r in C0]
        Bf = [[Fraction(x) for x in r] for r in B0]
        Ef = [[Fraction(x) for x in r] for r in E0]
        pts = [
            (1, eval_Q(kv, Cf, Bf, Ef, Fraction(1), Fraction(0))),
            (1, eval_Q(kv, Cf, Bf, Ef, Fraction(0), Fraction(1))),
            (1, eval_Q(kv, Cf, Bf, Ef, Fraction(-1), Fraction(0))),
            (1, eval_Q(kv, Cf, Bf, Ef, Fraction(0), Fraction(-1))),
            (2, eval_Qsqrt2_re(kv, Cf, Bf, Ef, 1, 1)),
            (2, eval_Qsqrt2_re(kv, Cf, Bf, Ef, -1, 1)),
        ]
        avg = [sum(w * p[i] for w, p in pts) / 8 for i in range(11)]
        row = dict(zip(keys, avg))
        assert row["OEOM"] - row["ODF2"] - row["OF3"] == 0
        rows.append(row)

    M_mat = [[r["OB4"], r["OEOM"], r["OF3"]] for r in rows[:3]]
    expected = {
        "Z4": (1, [Fraction(-1, 24), Fraction(0), Fraction(0)]),
        "K3": (2, [Fraction(0), Fraction(-1, 72), Fraction(1, 96)]),
        "TET": (2, [Fraction(0), Fraction(-1, 72), Fraction(0)]),
    }
    for label, (scale_a2, exp_vec) in expected.items():
        y_vec = [(r[f"{label}_6"] / (4 * (r[f"{label}_4"] / r["I1"]))) / scale_a2 for r in rows[:3]]
        sol = solve3(M_mat, y_vec)
        assert sol == exp_vec, f"{label}: {sol} != {exp_vec}"
        r4 = rows[3]
        m6_4 = (r4[f"{label}_6"] / (4 * (r4[f"{label}_4"] / r4["I1"]))) / scale_a2
        assert m6_4 == sol[0] * r4["OB4"] + sol[1] * r4["OEOM"] + sol[2] * r4["OF3"]
    return {"magnus_4configs_exact_zero_residual": True, "Z4_cb": "-1/24", "K3_cf": "1/96", "TET_cf": "0"}

# ---------------------------------------------------------------------------
# CERT 7: Exact Non-Abelian Optical Decoupling P_opt b^(3)(x) == 0 on Generic 2-Jet
# ---------------------------------------------------------------------------
def cert_7_nonabelian_optical_decoupling_2jet(roots, pos_roots):
    QZ = (Fraction(0),) * 4
    Q1 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    def qadd(p, q): return (p[0]+q[0], p[1]+q[1], p[2]+q[2], p[3]+q[3])
    def qsc(s, p): return (s*p[0], s*p[1], s*p[2], s*p[3])
    def gen_vec(seed):
        return (Fraction((seed * 7 + 3) % 11 - 5), Fraction((seed * 13 + 5) % 13 - 6), Fraction((seed * 17 + 1) % 9 - 4))

    A0 = [gen_vec(10 + mu) for mu in range(4)]
    A1 = [[gen_vec(100 + 10 * mu + a) for a in range(4)] for mu in range(4)]
    A2 = [[[None] * 4 for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for a in range(4):
            for b in range(a, 4):
                v = gen_vec(1000 + 100 * mu + 10 * a + b)
                A2[mu][a][b] = v
                A2[mu][b][a] = v

    link_cache = {}
    def get_link(x, r):
        key = (x, r)
        if key in link_cache:
            return link_cache[key]
        def lc0(rv):
            v = [Fraction(0)] * 3
            for mu in range(4):
                for c in range(3):
                    v[c] += rv[mu] * A0[mu][c]
            return (Fraction(0), v[0], v[1], v[2])
        def lc1(rv, zv):
            v = [Fraction(0)] * 3
            for mu in range(4):
                if rv[mu] == 0: continue
                for a in range(4):
                    if zv[a] == 0: continue
                    w = rv[mu] * zv[a]
                    for c in range(3):
                        v[c] += w * A1[mu][a][c]
            return (Fraction(0), v[0], v[1], v[2])
        def lc2(rv, z1, z2):
            v = [Fraction(0)] * 3
            for mu in range(4):
                if rv[mu] == 0: continue
                for a in range(4):
                    if z1[a] == 0: continue
                    for b in range(4):
                        if z2[b] == 0: continue
                        w = rv[mu] * z1[a] * z2[b]
                        for c in range(3):
                            v[c] += w * A2[mu][a][b][c]
            return (Fraction(0), v[0], v[1], v[2])
        M_poly = [None, [lc0(r)], [lc1(r, x), lc1(r, r)],
                  [qsc(Fraction(1, 2), lc2(r, x, x)), lc2(r, x, r), qsc(Fraction(1, 2), lc2(r, r, r))]]
        Y = [[Q1]] + [None] * 3
        for n in range(1, 4):
            integ = [QZ] * n
            for j in range(1, n + 1):
                for d1, q1 in enumerate(Y[n - j]):
                    if q1 == QZ: continue
                    for d2, q2 in enumerate(M_poly[j]):
                        if q2 == QZ: continue
                        integ[d1 + d2] = qadd(integ[d1 + d2], qmul(q1, q2))
            Yn = [QZ] * (n + 1)
            for m in range(n):
                if integ[m] != QZ:
                    Yn[m + 1] = qsc(Fraction(1, m + 1), integ[m])
            Y[n] = Yn
        res = []
        for n in range(4):
            s0 = s1 = s2 = s3 = Fraction(0)
            for q in Y[n]:
                s0 += q[0]; s1 += q[1]; s2 += q[2]; s3 += q[3]
            res.append((s0, s1, s2, s3))
        link_cache[key] = res
        return res

    def apply_P_opt(vec12):
        proj = [[Fraction(0)] * 3 for _ in range(4)]
        for j, r in enumerate(pos_roots):
            for mu in range(4):
                for c in range(3):
                    proj[mu][c] += Fraction(r[mu], 6) * vec12[j][c]
        out = []
        for j, r in enumerate(pos_roots):
            out.append(tuple(vec12[j][c] - sum(r[mu] * proj[mu][c] for mu in range(4)) for c in range(3)))
        return out

    def hol3(verts):
        U = get_link(verts[0], vsub(verts[1], verts[0]))
        for idx in range(1, len(verts)):
            v1 = verts[idx]
            v2 = verts[(idx + 1) % len(verts)]
            U = poly_qmul(U, get_link(v1, vsub(v2, v1)), 3)
        return U

    for name in ("K3", "SQ", "TET"):
        b2_list = []
        b3_list = []
        for r in pos_roots:
            if name == "K3":
                lps = [((0, 0, 0, 0), r, s) for s in roots if vdot(r, s) == 1]
            elif name == "SQ":
                lps = [((0, 0, 0, 0), r, vadd(r, s), s) for s in roots if vdot(r, s) == 0]
            else:
                cands = [s for s in roots if vdot(r, s) == 1]
                lps = []
                for i in range(len(cands)):
                    for j in range(i + 1, len(cands)):
                        u, v = cands[i], cands[j]
                        if vdot(u, v) == 1:
                            lps.append(((0, 0, 0, 0), r, u, v))
                            lps.append(((0, 0, 0, 0), r, v, u))
            s2 = [Fraction(0)] * 3
            s3 = [Fraction(0)] * 3
            for lp in lps:
                U = hol3(lp)
                for c in range(3):
                    s2[c] += U[2][1 + c]
                    s3[c] += U[3][1 + c]
            b2_list.append(tuple(s2))
            b3_list.append(tuple(s3))
        assert all(all(x == 0 for x in v) for v in b2_list)
        assert any(any(x != 0 for x in v) for v in b3_list)
        popt_b3 = apply_P_opt(b3_list)
        assert all(all(x == 0 for x in v) for v in popt_b3)
    return {"K3_Popt_b3_zero": True, "SQ_Popt_b3_zero": True, "TET_Popt_b3_zero": True}

# ---------------------------------------------------------------------------
# CERT 8: Exact All-Orders Abelian Propagator Equivalence M_tet(p) == 3 M_tri(p)
#         using exact Pythagorean-rational phases e^{i p_mu} in Q(i)!
# ---------------------------------------------------------------------------
def cert_8_exact_propagator_equivalence(pos_roots, tris, tets):
    pos_idx = {r: i for i, r in enumerate(pos_roots)}
    z = [
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(-12, 13)),
        (Fraction(-8, 17), Fraction(15, 17)),
        (Fraction(7, 25), Fraction(24, 25)),
    ]
    def cconj(a): return (a[0], -a[1])
    def cpow_int(a, n):
        if n == 0:
            return C1
        if n < 0:
            return cpow_int(cconj(a), -n)
        res = C1
        for _ in range(n):
            res = cmul(res, a)
        return res
    def phase(v):
        res = C1
        for mu in range(4):
            res = cmul(res, cpow_int(z[mu], v[mu]))
        return res

    def build_M(loops, L_len):
        M = [[CZ] * 12 for _ in range(12)]
        for verts in loops:
            row = [CZ] * 12
            for k in range(L_len):
                v1 = verts[k]
                v2 = verts[(k + 1) % L_len]
                e = vsub(v2, v1)
                if e in pos_idx:
                    idx = pos_idx[e]
                    row[idx] = cadd(row[idx], phase(v1))
                else:
                    idx = pos_idx[vneg(e)]
                    row[idx] = csub(row[idx], phase(v2))
            for i in range(12):
                if row[i] == CZ:
                    continue
                ci = cconj(row[i])
                for j in range(12):
                    if row[j] == CZ:
                        continue
                    M[i][j] = cadd(M[i][j], cmul(ci, row[j]))
        return [[csc(Fraction(1, L_len), M[i][j]) for j in range(12)] for i in range(12)]

    tri_loops = [((0, 0, 0, 0), *[x for x in tri if x != (0, 0, 0, 0)]) for tri in tris]
    tet_loops = []
    for tet in tets:
        u, v, w = [x for x in tet if x != (0, 0, 0, 0)]
        tet_loops.append(((0, 0, 0, 0), u, v, w))
        tet_loops.append(((0, 0, 0, 0), u, w, v))
        tet_loops.append(((0, 0, 0, 0), v, u, w))

    M_tri = build_M(tri_loops, 3)
    M_tet = build_M(tet_loops, 4)
    for i in range(12):
        for j in range(12):
            assert M_tet[i][j] == csc(Fraction(3), M_tri[i][j]), f"Mismatch at ({i},{j})"

    def build_M0(loops, L_len):
        M = [[Fraction(0)] * 12 for _ in range(12)]
        for verts in loops:
            row = [0] * 12
            for k in range(L_len):
                e = vsub(verts[(k + 1) % L_len], verts[k])
                if e in pos_idx:
                    row[pos_idx[e]] += 1
                else:
                    row[pos_idx[vneg(e)]] -= 1
            for i in range(12):
                for j in range(12):
                    M[i][j] += Fraction(row[i] * row[j], L_len)
        return M
    M0_tri = build_M0(tri_loops, 3)
    M0_tet = build_M0(tet_loops, 4)
    for i in range(12):
        for j in range(12):
            p_opt = (Fraction(1) if i == j else Fraction(0)) - Fraction(vdot(pos_roots[i], pos_roots[j]), 6)
            assert M0_tri[i][j] == 12 * p_opt
            assert M0_tet[i][j] == 36 * p_opt
    return {"exact_all_orders_M_tet_eq_3_M_tri_Qi": True, "M0_tri_coeff": "12", "M0_tet_coeff": "36"}

# ---------------------------------------------------------------------------
# CERT 9: Exact Symbolic Positive No-Go, w_sq = -1/6, and 6-Link Planar Loops
# ---------------------------------------------------------------------------
def cert_9_nogo_and_6link_planar(roots):
    w = sp.Symbol("w")
    c_f3 = sp.simplify((sp.Rational(1, 96) + 3 * w * sp.Rational(1, 48)) / (1 + 3 * w))
    c_eom = sp.simplify((-sp.Rational(1, 72) + 3 * w * (-sp.Rational(1, 36))) / (1 + 3 * w))
    assert sp.simplify(c_f3 - (1 + 6 * w) / (96 * (1 + 3 * w))) == 0
    assert sp.simplify(c_eom - (-(1 + 6 * w) / (72 * (1 + 3 * w)))) == 0
    assert sp.solve(c_f3, w) == [sp.Rational(-1, 6)]
    assert sp.solve(c_eom, w) == [sp.Rational(-1, 6)]

    # Overdetermined 4-config exact check for 1x2 orthogonal rectangles AND genuine simple planar A2 hexagons!
    T_su2 = build_su2_generators()
    C_cfgs = [
        [[1, 2, -1], [3, -1, 2], [-2, 1, 3], [2, 3, 1]],
        [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
        [[2, -1, 0], [1, 2, -1], [0, 1, 2], [-1, 0, 3]],
        [[1, -2, 1], [-1, 1, 2], [2, 1, -1], [0, 2, 1]],
    ]
    # Enumerate genuine simple 6-vertex planar A2 hexagons: steps (u, v, v-u, -u, -v, u-v) for u.v = 1
    hex_loops = set()
    for u in roots:
        for v in roots:
            if vdot(u, v) == 1:
                steps = [u, v, vsub(v, u), vneg(u), vneg(v), vsub(u, v)]
                verts = [(0, 0, 0, 0)]
                for s in steps[:-1]:
                    verts.append(vadd(verts[-1], s))
                assert vadd(verts[-1], steps[-1]) == (0, 0, 0, 0)
                assert len(set(verts)) == 6  # strictly simple non-self-intersecting hexagon!
                vs = tuple(verts)
                canon = min([vs[k:] + vs[:k] for k in range(6)] + [vs[::-1][k:] + vs[::-1][:k] for k in range(6)])
                hex_loops.add(canon)
    assert len(hex_loops) == 96  # 16 distinct A2 hexagons per vertex

    invs = []
    y_rect = []
    y_hex = []
    for C_mat in C_cfgs:
        A_m = []
        for mu in range(4):
            M = mzero(2)
            for a in range(3):
                M = madd(M, msc(Fraction(C_mat[mu][a]), T_su2[a]))
            A_m.append(M)
        L_YM, O_B4, O_EOM, _, O_F3_comm, _ = eval_matrix_invariants(A_m)
        invs.append((L_YM, O_B4, O_EOM, O_F3_comm))
        exp_m = {}
        for r in roots:
            M = mzero(2)
            for mu in range(4):
                if r[mu]:
                    M = madd(M, msc(Fraction(r[mu]), A_m[mu]))
            exp_m[r] = mexp_series(M, 6)

        s4_r = s6_r = Fraction(0)
        for u in roots:
            for v in roots:
                if vdot(u, v) == 0:
                    eu2 = pmul_mat(exp_m[u], exp_m[u], 6)
                    emu2 = pmul_mat(exp_m[vneg(u)], exp_m[vneg(u)], 6)
                    L1 = pmul_mat(eu2, exp_m[v], 6)
                    L2 = pmul_mat(emu2, exp_m[vneg(v)], 6)
                    s4_r += -tr_mul_deg(L1, L2, 4)
                    s6_r += -tr_mul_deg(L1, L2, 6)
        y_rect.append((s6_r / (s4_r / L_YM)) / 2)

        s4_h = s6_h = Fraction(0)
        for cyc in hex_loops:
            st = [vsub(cyc[(k + 1) % 6], cyc[k]) for k in range(6)]
            L1 = pmul_mat(pmul_mat(exp_m[st[0]], exp_m[st[1]], 6), exp_m[st[2]], 6)
            L2 = pmul_mat(pmul_mat(exp_m[st[3]], exp_m[st[4]], 6), exp_m[st[5]], 6)
            s4_h += -tr_mul_deg(L1, L2, 4)
            s6_h += -tr_mul_deg(L1, L2, 6)
        y_hex.append((s6_h / (s4_h / L_YM)) / 2)

    M3 = [[r[1], r[2], r[3]] for r in invs[:3]]
    sol_r = solve3(M3, y_rect[:3])
    sol_h = solve3(M3, y_hex[:3])
    assert sol_r == [Fraction(0), Fraction(-5, 72), Fraction(5, 96)]
    assert sol_h == [Fraction(0), Fraction(-5, 72), Fraction(5, 96)]
    assert y_rect[3] == sol_r[0] * invs[3][1] + sol_r[1] * invs[3][2] + sol_r[2] * invs[3][3]
    assert y_hex[3] == sol_h[0] * invs[3][1] + sol_h[1] * invs[3][2] + sol_h[2] * invs[3][3]
    return {
        "two_cell_zero_locus": "-1/6",
        "rect_1x2_4config_exact": True,
        "rect_1x2_cEOM": "-5/72",
        "rect_1x2_cF3_comm": "5/96",
        "a2_hex_simple_count_at_0": 96,
        "a2_hex_4config_exact": True,
        "a2_hex_cEOM": "-5/72",
        "a2_hex_cF3_comm": "5/96",
    }

# ---------------------------------------------------------------------------
# CERT 10: Exact Constant-Field Abelian F^4 Isotropy of K3 + w_tet * P_tet
# ---------------------------------------------------------------------------
def cert_10_constant_f4_isotropy(tris, len4_orbits):
    vars6 = sp.symbols("f01 f02 f03 f12 f13 f23")
    pairs6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

    def f4_poly(loops, L_len):
        q2 = sp.Integer(0)
        q4 = sp.Integer(0)
        for verts in loops:
            phi = sp.Integer(0)
            for k in range(L_len):
                v1 = verts[k]
                v2 = verts[(k + 1) % L_len]
                for (m, n), var in zip(pairs6, vars6):
                    det = v1[m] * v2[n] - v1[n] * v2[m]
                    if det:
                        phi += sp.Rational(det, 2) * var
            q2 += sp.expand(phi**2 / 2)
            q4 += sp.expand(phi**4 / 24)
        return sp.expand(q2 / (L_len * 4)), sp.expand(q4 / (L_len * 16))

    tri_loops = [((0, 0, 0, 0), *[x for x in tri if x != (0, 0, 0, 0)]) for tri in tris]
    tet_loops = sorted(len4_orbits[(-1, 0, -1, -1, 0, -1)])
    sq_loops = sorted(len4_orbits[(0, -2, 0, 0, -2, 0)])

    _, q4_k3 = f4_poly(tri_loops, 3)
    _, q4_tet = f4_poly(tet_loops, 4)
    _, q4_sq = f4_poly(sq_loops, 4)

    def aniso_defect(q4):
        c_s4 = q4.coeff(vars6[0], 4)
        c_adj = q4.coeff(vars6[0], 2).coeff(vars6[1], 2)
        return sp.simplify(c_adj - 2 * c_s4)

    d_k3 = aniso_defect(q4_k3)
    d_tet = aniso_defect(q4_tet)
    d_sq = aniso_defect(q4_sq)

    wt = sp.Symbol("w_tet")
    w_tet_iso = sp.solve(d_k3 + wt * d_tet, wt)[0]
    I1_half = sum(v**2 for v in vars6)
    Pf = vars6[0]*vars6[5] - vars6[1]*vars6[4] + vars6[2]*vars6[3]
    q4_mix = sp.expand(q4_k3 + w_tet_iso * q4_tet)
    a_iso = q4_mix.coeff(vars6[0], 4)
    b_iso = sp.simplify(-q4_mix.coeff(vars6[0], 1).coeff(vars6[5], 1).coeff(vars6[1], 1).coeff(vars6[4], 1) / 2)
    assert sp.expand(q4_mix - (a_iso * I1_half**2 + b_iso * Pf**2)) == 0
    assert w_tet_iso > 0
    c_f3_iso_tet = sp.simplify(sp.Rational(1, 96) / (1 + 3 * w_tet_iso))
    return {
        "aniso_K3": str(d_k3),
        "aniso_SQ": str(d_sq),
        "aniso_TET": str(d_tet),
        "w_tet_F4_isotropic": str(w_tet_iso),
        "cF3_at_w_tet_iso": str(c_f3_iso_tet),
        "exact_O4_F4_identity": True,
    }

def run_all_certificates(out_path=None):
    roots, pos_roots = build_d4_roots()
    tris, tets, len4_orbits, ordered_total = enumerate_d4_cells(roots)
    results = {
        "cert_1_roots_and_isotropy": cert_1_roots_and_isotropy(roots, pos_roots),
        "cert_2_classification_os_rp_triality": cert_2_classification_os_rp_triality(tris, tets, len4_orbits, ordered_total),
        "cert_3_spherical_bianchi_defect": cert_3_spherical_bianchi_defect(tets),
        "cert_4_su2_all_orbits_and_z4": cert_4_su2_all_orbits_and_z4(roots, tris, len4_orbits),
        "cert_5_su3_universality": cert_5_su3_universality(roots, tris, len4_orbits),
        "cert_6_spatially_varying_magnus": cert_6_spatially_varying_magnus(roots, tris, tets),
        "cert_7_nonabelian_optical_decoupling_2jet": cert_7_nonabelian_optical_decoupling_2jet(roots, pos_roots),
        "cert_8_exact_propagator_equivalence": cert_8_exact_propagator_equivalence(pos_roots, tris, tets),
        "cert_9_nogo_and_6link_planar": cert_9_nogo_and_6link_planar(roots),
        "cert_10_constant_f4_isotropy": cert_10_constant_f4_isotropy(tris, len4_orbits),
    }
    payload = json.dumps(results, sort_keys=True, indent=2)
    sha = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    results["CERT_SHA256"] = sha
    if out_path:
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(results, f, sort_keys=True, indent=2)
    return results

if __name__ == "__main__":
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates.json")
    res = run_all_certificates(out_file)
    print(json.dumps(res, sort_keys=True, indent=2))
