#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational (Q) verifier for 2-block
S_{n1} x S_{n2} lattice sphere covering certificates.

Uses only the Python 3 standard library. Performs exact integer and rational
(Fraction) arithmetic throughout the proof with zero floating-point arithmetic
and zero numerical tolerances; 70-digit decimal.Decimal is used only to print
Theta(L).

For each certificate JSON, this script independently verifies:
  1. Glue subgroup closure H <= (Z/mZ)^2, metric positive-definiteness
     (a2 > 0, d11 > 0, d22 > 0, det_m > 0), exact Gram determinant
     det(G) = a2^(n2 - 1) * det_m / |H|^2, and exact HNF lattice basis Gram
     matrix verification against gram_matrix_Q.
  2. Exact integer-scaled reconstruction of the double affine Weyl tube walls
     and the double-staircase constraint bank V_bank, together with an exact-Q
     proof that every excluded double-staircase vector satisfies
     min_{x in [-1, 3]^d} Q(x - v) > r2_bank_bound.
  3. Exact canonicality canon(rep) == rep and uniqueness of every listed
     orbit representative, plus exact match against listed orbits_r2.
  4. Exact feasibility, full rank D = d + 1, exact tangent-cone extreme ray
     enumeration (Bareiss fraction-free inversion with direct A*r = -alpha*e_c
     certificate for simple vertices; exact integer Motzkin-Burger double
     description for non-simple vertices), and exact edge closure:
       - every non-vertical extreme ray hits a G-image of a listed orbit,
       - exact Fraction equality endpoint_R2 == listed_orbit_R2,
       - explicit exact-Q finite-bank completeness proof at EVERY vertex AND
         at EVERY edge endpoint BEFORE canonicalization: verifying both
         x in [-1, 3]^d and R^2(x) <= r2_bank_bound in exact arithmetic,
         which implies strictly Q(x - v) > R^2(x) for every double-staircase
         vector outside V_bank (while every non-staircase vector is dominated
         on T by its double-staircase representative, and by affineness of
         lifted halfspaces no outside vector tightens any closed edge).
  5. Exact covering radius squared R^2 = max_i (Q(x_i) - t_i) <= r2_bank_bound,
     deepest-hole witness consistency, and 70-digit Chudnovsky-Decimal
     computation of Theta(L).
"""
import argparse
import decimal
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from operator import mul


def staircase_int(n, T):
    q, r = divmod(T, n)
    return [q + 1 if i >= n - r else q for i in range(n)]


def min_q2_rect_exact(m11, m12, m22, a1, b1, a2, b2):
    """Exact rational minimum of PD form m11*x^2 + 2*m12*x*y + m22*y^2 on [a1,b1]x[a2,b2]."""
    if a1 <= 0 <= b1 and a2 <= 0 <= b2:
        return Fraction(0)

    def eval_q(x, y):
        return m11 * x * x + 2 * m12 * x * y + m22 * y * y

    def clamp(v, lo, hi):
        return lo if v < lo else (hi if v > hi else v)

    return min(
        eval_q(a1, a2),
        eval_q(a1, b2),
        eval_q(b1, a2),
        eval_q(b1, b2),
        eval_q(a1, clamp(-m12 * a1 / m22, a2, b2)),
        eval_q(b1, clamp(-m12 * b1 / m22, a2, b2)),
        eval_q(clamp(-m12 * a2 / m11, a1, b1), a2),
        eval_q(clamp(-m12 * b2 / m11, a1, b1), b2),
    )


def dist2_box_m13_exact(vec_frac):
    """Exact squared Euclidean distance from vec_frac to the hypercube [-1, 3]^k."""
    tot = Fraction(0)
    for v in vec_frac:
        if v < -1:
            d = -1 - v
            tot += d * d
        elif v > 3:
            d = v - 3
            tot += d * d
    return tot


def fmt_dec(f, places=4):
    with decimal.localcontext() as ctx:
        ctx.prec = 30
        d = decimal.Decimal(f.numerator) / decimal.Decimal(f.denominator)
        return f"{d:.{places}f}"


def theta_decimal(d, r2_frac, det_frac, prec=70):
    with decimal.localcontext() as ctx:
        ctx.prec = prec
        C = 426880 * decimal.Decimal(10005).sqrt()
        M = decimal.Decimal(1)
        L = decimal.Decimal(13591409)
        X = decimal.Decimal(1)
        K = decimal.Decimal(6)
        S = L
        for i in range(1, prec // 12 + 3):
            M = (M * (K ** 3 - 16 * K)) // (i ** 3)
            L += 545140134
            X *= -262537412640768000
            S += decimal.Decimal(M * L) / X
            K += 12
        pi = C / S
        if d % 2 == 0:
            gv = decimal.Decimal(math.factorial(d // 2))
        else:
            k = d // 2
            df = 1
            for j in range(1, 2 * k + 2, 2):
                df *= j
            gv = decimal.Decimal(df) * pi.sqrt() / decimal.Decimal(2 ** (k + 1))
        r2_d = decimal.Decimal(r2_frac.numerator) / decimal.Decimal(r2_frac.denominator)
        det_d = decimal.Decimal(det_frac.numerator) / decimal.Decimal(det_frac.denominator)
        prod = pi * r2_d
        num = (prod ** (d // 2)) if (d % 2 == 0) else ((prod ** (d // 2)) * prod.sqrt())
        return str(+(num / (gv * det_d.sqrt())))


def bareiss_rays(A_int):
    D = len(A_int)
    D2 = 2 * D
    M = [A_int[i][:] + [1 if i == j else 0 for j in range(D)] for i in range(D)]
    prev_piv = 1
    for k in range(D):
        piv = next((r for r in range(k, D) if M[r][k] != 0), None)
        if piv is None:
            return None
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
        pk = M[k][k]
        rk = M[k]
        for i in range(D):
            if i == k:
                continue
            ri = M[i]
            mik = ri[k]
            if mik == 0:
                if pk != prev_piv:
                    for j in range(D2):
                        if j != k and ri[j] != 0:
                            ri[j] = (pk * ri[j]) // prev_piv
            else:
                for j in range(D2):
                    if j != k:
                        ri[j] = (pk * ri[j] - mik * rk[j]) // prev_piv
                ri[k] = 0
        prev_piv = pk
    if prev_piv == 0:
        return None
    sgn = -1 if prev_piv > 0 else 1
    rays = []
    for c in range(D):
        vec = [sgn * M[r][D + c] for r in range(D)]
        g = math.gcd(*vec)
        if g > 1:
            vec = [v // g for v in vec]
        rays.append(vec)
    # Self-certify exact inversion: A_int * r_c == -alpha_c * e_c with alpha_c > 0
    for c in range(D):
        rc = rays[c]
        for i in range(D):
            dot = sum(map(mul, A_int[i], rc))
            if i == c:
                if dot >= 0:
                    return None
            else:
                if dot != 0:
                    return None
    return rays


def select_basis(M_rows, D):
    chosen, pivots = [], []
    for idx, row in enumerate(M_rows):
        v = [Fraction(x) for x in row]
        for pc, pr in pivots:
            if v[pc] != 0:
                fac = v[pc]
                for j in range(pc, D):
                    v[j] -= fac * pr[j]
        pc = next((j for j in range(D) if v[j] != 0), None)
        if pc is not None:
            pv = v[pc]
            for j in range(pc, D):
                v[j] /= pv
            pivots.append((pc, v))
            chosen.append(idx)
            if len(chosen) == D:
                return chosen
    return None


def ddm_rays_int(M_rows, D):
    bidx = select_basis(M_rows, D)
    assert bidx is not None, "Rank-deficient active cone"
    rem = [i for i in range(len(M_rows)) if i not in bidx]
    rays = bareiss_rays([M_rows[i] for i in bidx])
    assert rays is not None, "Singular basis in DDM"
    full = (1 << D) - 1
    zsets = [full ^ (1 << c) for c in range(D)]
    for step_k, rid in enumerate(rem):
        a = M_rows[rid]
        bit = 1 << (D + step_k)
        vals = [sum(map(mul, a, r)) for r in rays]
        neg = [i for i, v in enumerate(vals) if v < 0]
        zer = [i for i, v in enumerate(vals) if v == 0]
        pos = [i for i, v in enumerate(vals) if v > 0]
        if not pos:
            for i in zer:
                zsets[i] |= bit
            continue
        nr = [rays[i] for i in neg] + [rays[i] for i in zer]
        nz = [zsets[i] for i in neg] + [zsets[i] | bit for i in zer]
        nc = len(rays)
        for i in neg:
            zi, vi, ri = zsets[i], vals[i], rays[i]
            for j in pos:
                cm = zi & zsets[j]
                if cm.bit_count() < D - 2:
                    continue
                if any(k != i and k != j and (cm & zsets[k]) == cm for k in range(nc)):
                    continue
                vj, rj = vals[j], rays[j]
                vec = [vj * ri[col] - vi * rj[col] for col in range(D)]
                g = math.gcd(*vec)
                if g > 1:
                    vec = [v // g for v in vec]
                nr.append(vec)
                nz.append(cm | bit)
        rays, zsets = nr, nz
    for r in rays:
        assert any(v != 0 for v in r), "Zero ray in DDM"
        for row in M_rows:
            assert sum(map(mul, row, r)) <= 0, "Infeasible ray in DDM"
    return rays


def verify_hnf_gram_matrix(n1, n2, m, glues_int, a2_f, c11_f, c12_f, c22_f, gram_json):
    """Independently reconstruct the exact HNF basis of Lambda = Z^d + H/m and check B^T Q B."""
    d = n1 + n2
    H_sz = len(glues_int)
    cols_m = []
    for i in range(d):
        v = [0] * d
        v[i] = m
        cols_m.append(v)
    for g1, g2 in glues_int:
        if g1 != 0 or g2 != 0:
            cols_m.append([g1] * n1 + [g2] * n2)
    M_gen = [row[:] for row in cols_m]
    basis_m = []
    for col in range(d):
        while True:
            nz = [r for r in range(len(M_gen)) if M_gen[r][col] != 0]
            if not nz:
                break
            for r in nz:
                if M_gen[r][col] < 0:
                    M_gen[r] = [-x for x in M_gen[r]]
            if len(nz) == 1:
                basis_m.append(M_gen.pop(nz[0]))
                break
            piv = min(nz, key=lambda r: M_gen[r][col])
            pv = M_gen[piv][col]
            for r in nz:
                if r != piv:
                    q_div = M_gen[r][col] // pv
                    M_gen[r] = [M_gen[r][j] - q_div * M_gen[piv][j] for j in range(d)]
    assert len(basis_m) == d, "HNF basis rank mismatch"
    diag_prod = 1
    for i in range(d):
        diag_prod *= basis_m[i][i]
    assert diag_prod * H_sz == m ** d, "HNF basis index mismatch"
    B_q = [[Fraction(basis_m[i][j], m) for j in range(d)] for i in range(d)]
    assert len(gram_json) == d and all(len(row) == d for row in gram_json), "gram_matrix_Q shape mismatch"
    for i in range(d):
        bi = B_q[i]
        s1i = sum(bi[:n1])
        s2i = sum(bi[n1:])
        for j in range(d):
            bj = B_q[j]
            s1j = sum(bj[:n1])
            s2j = sum(bj[n1:])
            val = (
                sum(bi[k] * bj[k] for k in range(n1))
                + a2_f * sum(bi[n1 + k] * bj[n1 + k] for k in range(n2))
                + c11_f * s1i * s1j
                + c12_f * (s1i * s2j + s2i * s1j)
                + c22_f * s2i * s2j
            )
            assert Fraction(gram_json[i][j]) == val, f"gram_matrix_Q[{i}][{j}] mismatch"


def canon_2b_key_int(Nx, Dy, n1, n2, m, glues_int):
    """Exact canonical representative in G * x under G = ((S_{n1} x S_{n2}) x {+-1}) ltimes Lambda."""
    mDy = m * Dy
    Mx = [m * v for v in Nx]
    best = None
    for sgn in (1, -1):
        b1 = Mx[:n1] if sgn == 1 else [-v for v in reversed(Mx[:n1])]
        b2 = Mx[n1:] if sgn == 1 else [-v for v in reversed(Mx[n1:])]
        for g1, g2 in glues_int:
            sh_g1 = g1 * Dy
            sh_g2 = g2 * Dy
            best1 = None
            for r1 in range(n1):
                y0 = b1[r1] + sh_g1
                f1 = y0 // mDy
                sh = f1 * mDy
                z0 = y0 - sh
                if best1 is not None and z0 > best1[0]:
                    continue
                z = [z0]
                better = (best1 is None) or (z0 < best1[0])
                worse = False
                for i in range(1, n1):
                    yi = (b1[r1 + i] if (r1 + i < n1) else (b1[r1 + i - n1] + mDy)) + sh_g1
                    zi = yi - sh
                    z.append(zi)
                    if not better:
                        if zi < best1[i]:
                            better = True
                        elif zi > best1[i]:
                            worse = True
                            break
                if not worse and better:
                    best1 = tuple(z)
            if best is not None and best1 > best[:n1]:
                continue
            best2 = None
            for r2 in range(n2):
                y0 = b2[r2] + sh_g2
                f2 = y0 // mDy
                sh = f2 * mDy
                z0 = y0 - sh
                if best2 is not None and z0 > best2[0]:
                    continue
                z = [z0]
                better = (best2 is None) or (z0 < best2[0])
                worse = False
                for j in range(1, n2):
                    yj = (b2[r2 + j] if (r2 + j < n2) else (b2[r2 + j - n2] + mDy)) + sh_g2
                    zj = yj - sh
                    z.append(zj)
                    if not better:
                        if zj < best2[j]:
                            better = True
                        elif zj > best2[j]:
                            worse = True
                            break
                if not worse and better:
                    best2 = tuple(z)
            cand = best1 + best2
            if best is None or cand < best:
                best = cand
    g = math.gcd(mDy, *best)
    return (mDy // g, tuple(v // g for v in best))


_G2 = {}


def _init_w2(
    n1, n2, m, glues_int, Qc, A2, C11, C12, C22, L, r2_bound, A_int, b_int, n_walls, bank_compact, orbit_r2_map
):
    _G2.update(
        dict(
            n1=n1,
            n2=n2,
            m=m,
            glues_int=glues_int,
            Qc=Qc,
            A2=A2,
            C11=C11,
            C12=C12,
            C22=C22,
            L=L,
            r2_bound=r2_bound,
            A_int=A_int,
            b_int=b_int,
            n_walls=n_walls,
            bank_compact=bank_compact,
            orbit_r2_map=orbit_r2_map,
        )
    )


def _suffix_sums_slice(vec, start, length):
    """Return P of length `length` where P[r] = sum(vec[start + length - r : start + length]), plus total sum."""
    P = [0] * length
    acc = 0
    end = start + length
    for r in range(1, length):
        acc += vec[end - r]
        P[r] = acc
    return P, acc + vec[start]


def _verify_chunk2(chunk):
    n1 = _G2["n1"]
    n2 = _G2["n2"]
    m = _G2["m"]
    glues_int = _G2["glues_int"]
    Qc = _G2["Qc"]
    A2 = _G2["A2"]
    C11 = _G2["C11"]
    C12 = _G2["C12"]
    C22 = _G2["C22"]
    L = _G2["L"]
    r2_bound = _G2["r2_bound"]
    A_int = _G2["A_int"]
    b_int = _G2["b_int"]
    n_walls = _G2["n_walls"]
    bank_compact = _G2["bank_compact"]
    orbit_r2_map = _G2["orbit_r2_map"]
    d = n1 + n2
    D = d + 1
    M_tot = len(A_int)
    beta1 = 2 * m * m * Qc
    beta2 = 2 * m * m * A2
    edges = 0
    max_deg = 0
    max_r2 = Fraction(-1)
    min_coord = Fraction(10)
    max_coord = Fraction(-10)

    for oid, (D_c, N_c) in chunk:
        # Exact lifting height t_c = max_{v in V_bank} (2<v, x_c>_Q - Q(v))
        P1_x, s1 = _suffix_sums_slice(N_c, 0, n1)
        P2_x, s2 = _suffix_sums_slice(N_c, n1, n2)
        B1P1_x = [beta1 * v for v in P1_x]
        B2P2_x = [beta2 * v for v in P2_x]
        max_num = None
        for a1, r1, a2, r2_idx, bj in bank_compact:
            v = a1 * s1 + B1P1_x[r1] + a2 * s2 + B2P2_x[r2_idx] - D_c * bj
            if max_num is None or v > max_num:
                max_num = v
        g_t = math.gcd(abs(max_num), L)
        L_red = L // g_t
        Dy = D_c * L_red
        Ny = [v * L_red for v in N_c] + [max_num // g_t]

        # Exact R^2 = Q(x_c) - t_c and match against listed orbit R^2
        N1 = N_c[:n1]
        N2 = N_c[n1:]
        n1sq = sum(map(mul, N1, N1))
        n2sq = sum(map(mul, N2, N2))
        q_num = Qc * n1sq + A2 * n2sq + C11 * s1 * s1 + 2 * C12 * s1 * s2 + C22 * s2 * s2
        r2 = Fraction(q_num, Qc * D_c * D_c) - Fraction(Ny[d], Dy)
        listed_r2 = orbit_r2_map[(D_c, N_c)]
        if r2 != listed_r2:
            raise AssertionError(f"Orbit {oid}: computed R^2 {r2} != listed {listed_r2}")
        if r2 > max_r2:
            max_r2 = r2

        # Exact finite-bank completeness at vertex via [-1, 3]^d & r2 <= r2_bound
        lo_v = min(N_c)
        hi_v = max(N_c)
        if lo_v < -D_c or hi_v > 3 * D_c:
            raise AssertionError(f"Orbit {oid} vertex outside [-1, 3]^d bank domain")
        if r2 > r2_bound:
            raise AssertionError(f"Orbit {oid} vertex R^2 {r2} > r2_bank_bound {r2_bound}")
        lo_f = Fraction(lo_v, D_c)
        hi_f = Fraction(hi_v, D_c)
        if lo_f < min_coord:
            min_coord = lo_f
        if hi_f > max_coord:
            max_coord = hi_f

        # Exact feasibility against ALL tube walls and bank constraints
        s1_y = s1 * L_red
        s2_y = s2 * L_red
        B1P1_y = [v * L_red for v in B1P1_x]
        B2P2_y = [v * L_red for v in B2P2_x]
        L_yt = L * Ny[d]
        slacks = []
        if n1 >= 2:
            for i in range(n1 - 1):
                slacks.append(Ny[i + 1] - Ny[i])
            slacks.append(Dy - Ny[n1 - 1] + Ny[0])
        if n2 >= 2:
            for j in range(n2 - 1):
                slacks.append(Ny[n1 + j + 1] - Ny[n1 + j])
            slacks.append(Dy - Ny[d - 1] + Ny[n1])
        for a1, r1, a2, r2_idx, bj in bank_compact:
            slacks.append(Dy * bj - (a1 * s1_y + B1P1_y[r1] + a2 * s2_y + B2P2_y[r2_idx] - L_yt))
        if min(slacks) < 0:
            raise AssertionError(f"Orbit {oid}: infeasible (min slack < 0)")
        act = [j for j in range(M_tot) if slacks[j] == 0]
        na = len(act)
        if na < D:
            raise AssertionError(f"Orbit {oid}: underdetermined (na={na} < {D})")
        if na > max_deg:
            max_deg = na

        M_act = [A_int[j] for j in act]
        rays = bareiss_rays(M_act) if na == D else ddm_rays_int(M_act, D)
        if rays is None:
            raise AssertionError(f"Orbit {oid}: singular active matrix or DDM failure")

        for r_dir in rays:
            if all(r_dir[i] == 0 for i in range(d)):
                if r_dir[d] <= 0:
                    raise AssertionError(f"Orbit {oid}: non-upward vertical ray")
                continue
            edges += 1
            best_num = None
            best_den = None
            # Check tube walls
            widx = 0
            if n1 >= 2:
                for i in range(n1 - 1):
                    au = r_dir[i] - r_dir[i + 1]
                    if au > 0:
                        sj = slacks[widx]
                        if sj == 0:
                            raise AssertionError(f"Orbit {oid}: active wall violated by ray")
                        if best_num is None or sj * best_den < best_num * au:
                            best_num = sj
                            best_den = au
                    widx += 1
                au = r_dir[n1 - 1] - r_dir[0]
                if au > 0:
                    sj = slacks[widx]
                    if sj == 0:
                        raise AssertionError(f"Orbit {oid}: active spread wall violated by ray")
                    if best_num is None or sj * best_den < best_num * au:
                        best_num = sj
                        best_den = au
                widx += 1
            if n2 >= 2:
                for j in range(n2 - 1):
                    au = r_dir[n1 + j] - r_dir[n1 + j + 1]
                    if au > 0:
                        sj = slacks[widx]
                        if sj == 0:
                            raise AssertionError(f"Orbit {oid}: active wall violated by ray")
                        if best_num is None or sj * best_den < best_num * au:
                            best_num = sj
                            best_den = au
                    widx += 1
                au = r_dir[d - 1] - r_dir[n1]
                if au > 0:
                    sj = slacks[widx]
                    if sj == 0:
                        raise AssertionError(f"Orbit {oid}: active spread wall violated by ray")
                    if best_num is None or sj * best_den < best_num * au:
                        best_num = sj
                        best_den = au
                widx += 1
            # Check all double-staircase bank constraints using exact decomposition
            P1_r, s1_r = _suffix_sums_slice(r_dir, 0, n1)
            P2_r, s2_r = _suffix_sums_slice(r_dir, n1, n2)
            B1P1_r = [beta1 * v for v in P1_r]
            B2P2_r = [beta2 * v for v in P2_r]
            neg_L_rt = -L * r_dir[d]
            j = n_walls
            for a1, r1, a2, r2_idx, _bj in bank_compact:
                au = a1 * s1_r + B1P1_r[r1] + a2 * s2_r + B2P2_r[r2_idx] + neg_L_rt
                if au > 0:
                    sj = slacks[j]
                    if sj == 0:
                        raise AssertionError(f"Orbit {oid}: active bank constraint violated by ray")
                    if best_num is None or sj * best_den < best_num * au:
                        best_num = sj
                        best_den = au
                j += 1
            if best_num is None or best_num <= 0:
                raise AssertionError(f"Orbit {oid}: unbounded non-vertical ray")
            g_st = math.gcd(best_num, best_den)
            bn = best_num // g_st
            bd = best_den // g_st
            Dy_nxt = Dy * bd
            Nx_nxt = [bd * Ny[i] + bn * r_dir[i] for i in range(d)]
            Nt_nxt = bd * Ny[d] + bn * r_dir[d]

            # Reduce exact endpoint (Nx_nxt, Nt_nxt, Dy_nxt) before squaring
            g_ep = math.gcd(Dy_nxt, Nt_nxt, *Nx_nxt)
            if g_ep > 1:
                Dy_nxt //= g_ep
                Nt_nxt //= g_ep
                Nx_nxt = [v // g_ep for v in Nx_nxt]

            # Exact endpoint R^2 = Q(x_nxt) - t_nxt BEFORE canonicalization
            if n1 >= 2:
                for i in range(n1 - 1):
                    if Nx_nxt[i] > Nx_nxt[i + 1]:
                        raise AssertionError(f"Orbit {oid}: edge endpoint violates block-1 ordering wall")
                if Nx_nxt[n1 - 1] - Nx_nxt[0] > Dy_nxt:
                    raise AssertionError(f"Orbit {oid}: edge endpoint violates block-1 spread wall")
            if n2 >= 2:
                for j in range(n2 - 1):
                    if Nx_nxt[n1 + j] > Nx_nxt[n1 + j + 1]:
                        raise AssertionError(f"Orbit {oid}: edge endpoint violates block-2 ordering wall")
                if Nx_nxt[d - 1] - Nx_nxt[n1] > Dy_nxt:
                    raise AssertionError(f"Orbit {oid}: edge endpoint violates block-2 spread wall")
            N1_nxt = Nx_nxt[:n1]
            N2_nxt = Nx_nxt[n1:]
            s1_nxt = sum(N1_nxt)
            s2_nxt = sum(N2_nxt)
            n1sq_nxt = sum(map(mul, N1_nxt, N1_nxt))
            n2sq_nxt = sum(map(mul, N2_nxt, N2_nxt))
            q_nxt_num = (
                Qc * n1sq_nxt
                + A2 * n2sq_nxt
                + C11 * s1_nxt * s1_nxt
                + 2 * C12 * s1_nxt * s2_nxt
                + C22 * s2_nxt * s2_nxt
            )
            endpoint_r2 = Fraction(q_nxt_num, Qc * Dy_nxt * Dy_nxt) - Fraction(Nt_nxt, Dy_nxt)

            # Exact finite-bank completeness at edge endpoint BEFORE canonicalization:
            # Explicit verification that x_nxt in [-1, 3]^d AND endpoint_r2 <= r2_bound.
            # Every excluded double-staircase vector satisfies min_{x in [-1,3]^d} Q(x-v) > r2_bound,
            # so Q(x_nxt - v) > endpoint_r2 strictly; by affineness of h_v, h_v > 0 on all of [y, y_nxt].
            lo_e = min(Nx_nxt)
            hi_e = max(Nx_nxt)
            if lo_e < -Dy_nxt or hi_e > 3 * Dy_nxt:
                raise AssertionError(
                    f"Orbit {oid}: pre-canonical edge endpoint outside [-1, 3]^d "
                    f"([{Fraction(lo_e, Dy_nxt)}, {Fraction(hi_e, Dy_nxt)}])"
                )
            if endpoint_r2 > r2_bound:
                raise AssertionError(
                    f"Orbit {oid}: pre-canonical endpoint R^2 {endpoint_r2} > r2_bank_bound {r2_bound}"
                )
            lo_ef = Fraction(lo_e, Dy_nxt)
            hi_ef = Fraction(hi_e, Dy_nxt)
            if lo_ef < min_coord:
                min_coord = lo_ef
            if hi_ef > max_coord:
                max_coord = hi_ef

            # Canonicalize endpoint and verify membership + exact Fraction R^2 identity
            k_nxt = canon_2b_key_int(Nx_nxt, Dy_nxt, n1, n2, m, glues_int)
            if k_nxt not in orbit_r2_map:
                raise AssertionError(f"Orbit {oid}: escaped edge to unlisted orbit")
            target_r2 = orbit_r2_map[k_nxt]
            if endpoint_r2 != target_r2:
                raise AssertionError(
                    f"Orbit {oid}: endpoint R^2 {endpoint_r2} != canonical orbit R^2 {target_r2}"
                )

    return edges, max_deg, max_r2, min_coord, max_coord


def verify_2block_file(path, n_workers=4):
    t0 = time.time()
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    assert cert.get("family") == "2block_S_{n1}xS_{n2}", f"Unexpected family in {path}: {cert.get('family')}"
    n1 = int(cert["n1"])
    n2 = int(cert["n2"])
    m = int(cert["m"])
    d = n1 + n2
    D = d + 1
    assert n1 >= 1 and n2 >= 1 and m >= 1 and d == int(cert["d"]), "Invalid block dimensions"
    glues_int = [tuple(int(x) for x in g) for g in cert["glues_int"]]
    a2_f = Fraction(cert["a2"])
    c11_f = Fraction(cert["c11"])
    c12_f = Fraction(cert["c12"])
    c22_f = Fraction(cert["c22"])
    r2_bound = Fraction(cert["r2_bank_bound"])
    assert r2_bound > 0, "Non-positive r2_bank_bound"

    # Axiom 1: Exact glue subgroup H <= (Z/mZ)^2, PD metric, det(G), and HNF Gram matrix
    gset = set(glues_int)
    assert len(gset) == len(glues_int), "Duplicate glue elements"
    assert all(0 <= g1 < m and 0 <= g2 < m for g1, g2 in glues_int), "Glue entry out of [0, m-1]"
    assert (0, 0) in gset, "Identity glue (0, 0) missing"
    for g1a, g2a in glues_int:
        for g1b, g2b in glues_int:
            assert ((g1a + g1b) % m, (g2a + g2b) % m) in gset, "Glue set not closed under addition mod m"
    H_sz = len(glues_int)
    assert a2_f > 0, "a2 must be positive"
    d11 = 1 + n1 * c11_f
    d22 = a2_f + n2 * c22_f
    det_m = d11 * d22 - n1 * n2 * c12_f * c12_f
    assert d11 > 0 and d22 > 0 and det_m > 0, "2-block quadratic form Q is not positive definite"
    det_g = (a2_f ** (n2 - 1)) * det_m / Fraction(H_sz * H_sz)
    assert det_g == Fraction(cert["det_gram"]), f"det(G) mismatch: {det_g} != {cert['det_gram']}"
    if "gram_matrix_Q" in cert:
        verify_hnf_gram_matrix(n1, n2, m, glues_int, a2_f, c11_f, c12_f, c22_f, cert["gram_matrix_Q"])

    # Axiom 2: Exact integer-scaled double-staircase bank with strict completeness over [-1, 3]^d
    ms11 = Fraction(1, n1) + c11_f
    ms22 = a2_f / n2 + c22_f
    ms12 = c12_f
    det_ms = ms11 * ms22 - ms12 * ms12
    assert ms11 > 0 and ms22 > 0 and det_ms > 0, "Sum-space form M_S is not positive definite"
    mc_psd = c11_f >= 0 and c22_f >= 0 and (c11_f * c22_f - c12_f * c12_f) >= 0

    # Strict rational outer box containing {Q_S(S1, S2) <= r2_bound}
    b1_sq = r2_bound * ms22 / det_ms
    b2_sq = r2_bound * ms11 / det_ms
    d1_rad = math.isqrt(b1_sq.numerator // b1_sq.denominator) + 2
    d2_rad = math.isqrt(b2_sq.numerator // b2_sq.denominator) + 2
    assert Fraction(d1_rad * d1_rad) > b1_sq and Fraction(d2_rad * d2_rad) > b2_sq
    T1_lo = -2 * n1 - d1_rad
    T1_hi = 3 * n1 + d1_rad
    T2_lo = -2 * n2 - d2_rad
    T2_hi = 3 * n2 + d2_rad

    Qc = math.lcm(a2_f.denominator, c11_f.denominator, c12_f.denominator, c22_f.denominator)
    A2 = int(a2_f * Qc)
    C11 = int(c11_f * Qc)
    C12 = int(c12_f * Qc)
    C22 = int(c22_f * Qc)
    L = m * m * Qc

    A_int, b_int = [], []
    if n1 >= 2:
        for i in range(n1 - 1):
            r = [0] * D
            r[i] = 1
            r[i + 1] = -1
            A_int.append(r)
            b_int.append(0)
        r = [0] * D
        r[n1 - 1] = 1
        r[0] = -1
        A_int.append(r)
        b_int.append(1)
    if n2 >= 2:
        for j in range(n2 - 1):
            r = [0] * D
            r[n1 + j] = 1
            r[n1 + j + 1] = -1
            A_int.append(r)
            b_int.append(0)
        r = [0] * D
        r[d - 1] = 1
        r[n1] = -1
        A_int.append(r)
        b_int.append(1)
    n_walls = len(A_int)

    beta1 = 2 * m * m * Qc
    beta2 = 2 * m * m * A2
    bank_compact = []
    st1 = {T: staircase_int(n1, T) for T in range(T1_lo, T1_hi + 1)}
    st2 = {T: staircase_int(n2, T) for T in range(T2_lo, T2_hi + 1)}
    for g1, g2 in glues_int:
        g1f = Fraction(g1, m)
        g2f = Fraction(g2, m)
        for T1 in range(T1_lo, T1_hi + 1):
            q1, r1 = divmod(T1, n1)
            u1 = [m * zi + g1 for zi in st1[T1]]
            d1_box = dist2_box_m13_exact([Fraction(ui, m) for ui in u1])
            if mc_psd and d1_box > r2_bound:
                continue
            U1 = sum(u1)
            u1sq = sum(ui * ui for ui in u1)
            a1_s = -n1 - n1 * g1f - T1
            b1_s = 3 * n1 - n1 * g1f - T1
            for T2 in range(T2_lo, T2_hi + 1):
                q2, r2_idx = divmod(T2, n2)
                u2 = [m * zi + g2 for zi in st2[T2]]
                if mc_psd:
                    d2_box = a2_f * dist2_box_m13_exact([Fraction(uj, m) for uj in u2])
                    if d1_box + d2_box > r2_bound:
                        continue
                a2_s = -n2 - n2 * g2f - T2
                b2_s = 3 * n2 - n2 * g2f - T2
                if min_q2_rect_exact(ms11, ms12, ms22, a1_s, b1_s, a2_s, b2_s) > r2_bound:
                    continue
                U2 = sum(u2)
                u2sq = sum(uj * uj for uj in u2)
                sh1 = C11 * U1 + C12 * U2
                sh2 = C12 * U1 + C22 * U2
                row_a = (
                    [2 * m * (Qc * ui + sh1) for ui in u1]
                    + [2 * m * (A2 * uj + sh2) for uj in u2]
                    + [-L]
                )
                bj = Qc * u1sq + A2 * u2sq + C11 * U1 * U1 + 2 * C12 * U1 * U2 + C22 * U2 * U2
                a1 = 2 * m * (Qc * (m * q1 + g1) + sh1)
                a2 = 2 * m * (A2 * (m * q2 + g2) + sh2)
                # Self-check exact algebraic identity of compact double-staircase row
                assert all(row_a[i] == (a1 + beta1 if i >= n1 - r1 else a1) for i in range(n1))
                assert all(row_a[n1 + k] == (a2 + beta2 if k >= n2 - r2_idx else a2) for k in range(n2))
                A_int.append(row_a)
                b_int.append(bj)
                bank_compact.append((a1, r1, a2, r2_idx, bj))

    if "bank_size" in cert:
        assert len(A_int) == int(cert["bank_size"]), f"Bank size mismatch: {len(A_int)} != {cert['bank_size']}"

    # Axiom 3: Parse all listed orbit representatives and verify exact canonicality
    orbits_x = cert["orbits_x"]
    orbits_r2 = cert["orbits_r2"]
    assert len(orbits_x) == int(cert["n_orbits"]) >= 1, "n_orbits mismatch"
    assert len(orbits_r2) == len(orbits_x), "orbits_r2 length mismatch"

    orbits_parsed = []
    orbit_r2_map = {}
    for oid, xs in enumerate(orbits_x):
        assert len(xs) == d, f"Orbit {oid}: wrong dimension"
        xf = [Fraction(s) for s in xs]
        Dy = 1
        for v in xf:
            Dy = math.lcm(Dy, v.denominator)
        Nx = tuple(int(v * Dy) for v in xf)
        g = math.gcd(Dy, *Nx)
        raw_key = (Dy // g, tuple(v // g for v in Nx))
        # Exact canonicality check: assert canon(rep) == rep
        ck = canon_2b_key_int(Nx, Dy, n1, n2, m, glues_int)
        assert ck == raw_key, f"Orbit {oid}: listed representative is not canonical"
        assert raw_key not in orbit_r2_map, f"Orbit {oid}: duplicate orbit representative"
        orbit_r2_map[raw_key] = Fraction(orbits_r2[oid])
        orbits_parsed.append((oid, raw_key))

    # Axiom 4: Exact verification of all vertices, tangent cones, edges, and bank completeness
    eff_workers = max(1, min(n_workers, len(orbits_parsed)))
    chunks = [ch for ch in (orbits_parsed[i::eff_workers] for i in range(eff_workers)) if ch]
    tot_edges = 0
    max_deg = 0
    max_r2 = Fraction(-1)
    min_coord = Fraction(10)
    max_coord = Fraction(-10)

    if len(chunks) == 1:
        _init_w2(
            n1, n2, m, glues_int, Qc, A2, C11, C12, C22, L, r2_bound, A_int, b_int, n_walls, bank_compact, orbit_r2_map
        )
        tot_edges, max_deg, max_r2, min_coord, max_coord = _verify_chunk2(chunks[0])
    else:
        with ProcessPoolExecutor(
            max_workers=len(chunks),
            initializer=_init_w2,
            initargs=(
                n1,
                n2,
                m,
                glues_int,
                Qc,
                A2,
                C11,
                C12,
                C22,
                L,
                r2_bound,
                A_int,
                b_int,
                n_walls,
                bank_compact,
                orbit_r2_map,
            ),
        ) as ex:
            for e, md, mr2, lo_c, hi_c in ex.map(_verify_chunk2, chunks):
                tot_edges += e
                if md > max_deg:
                    max_deg = md
                if mr2 > max_r2:
                    max_r2 = mr2
                if lo_c < min_coord:
                    min_coord = lo_c
                if hi_c > max_coord:
                    max_coord = hi_c

    # Axiom 5: Global maximum R^2, deepest-hole witness, counts, and 70-digit Theta
    assert max_r2 <= r2_bound, "Exact bank completeness bound violated"
    assert max_r2 == Fraction(cert["max_r2"]), f"max_r2 mismatch: {max_r2} != {cert['max_r2']}"
    assert tot_edges == int(cert["n_edges_verified"]), f"Edge count mismatch: {tot_edges} != {cert['n_edges_verified']}"
    assert max_deg == int(cert["max_vertex_degree"]), f"Max degree mismatch: {max_deg} != {cert['max_vertex_degree']}"
    deep_oid = int(cert["deepest_orbit_id"])
    assert 0 <= deep_oid < len(orbits_x), "deepest_orbit_id out of range"
    assert [Fraction(s) for s in orbits_x[deep_oid]] == [Fraction(s) for s in cert["deepest_x"]], "deepest_x mismatch"
    assert Fraction(orbits_r2[deep_oid]) == max_r2, "deepest_orbit_id does not attain max_r2"

    th70 = theta_decimal(d, max_r2, det_g, prec=70)
    assert th70[:60] == cert["theta_exact_60digits"][:60], "Theta 60-digit mismatch"
    dt = time.time() - t0
    print(
        f"PASS [2-block exact Q] {os.path.basename(path)} | S_{n1}xS_{n2} (m={m}) | "
        f"{len(orbits_parsed)} orbits | {tot_edges} edges | 0 escaped | "
        f"coords in [{fmt_dec(min_coord)}, {fmt_dec(max_coord)}] subset [-1, 3] | "
        f"R^2={max_r2} <= {r2_bound} | Theta={th70[:22]} ({dt:.1f}s)",
        flush=True,
    )
    return {
        "file": os.path.basename(path),
        "d": d,
        "orbits": len(orbits_parsed),
        "edges": tot_edges,
        "max_deg": max_deg,
        "r2": str(max_r2),
        "theta": th70[:22],
        "elapsed_sec": dt,
    }


def collect_targets(paths):
    targets = []
    for p in paths:
        if os.path.isdir(p):
            for name in sorted(os.listdir(p)):
                if not name.endswith(".json"):
                    continue
                full = os.path.join(p, name)
                with open(full, "r", encoding="utf-8") as f:
                    hdr = json.load(f)
                if hdr.get("family") == "2block_S_{n1}xS_{n2}":
                    targets.append(full)
        else:
            targets.append(p)
    return targets


def main():
    parser = argparse.ArgumentParser(description="Exact rational verifier for 2-block S_{n1} x S_{n2} certificates.")
    parser.add_argument("paths", nargs="+", help="Certificate JSON file(s) or directory containing certificates.")
    parser.add_argument(
        "-w", "--workers", type=int, default=min(4, os.cpu_count() or 1),
        help="Worker processes per certificate (default: min(4, cpu_count)).",
    )
    args = parser.parse_args()
    targets = collect_targets(args.paths)
    if not targets:
        print("No matching 2-block certificates found.", file=sys.stderr)
        sys.exit(1)
    for t in targets:
        verify_2block_file(t, n_workers=args.workers)


if __name__ == "__main__":
    main()
