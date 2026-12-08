#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational (Q) verifier for 1-block L_{n,m}(c)
lattice sphere covering certificates.

Uses only the Python 3 standard library. Performs exact integer and rational
(Fraction) arithmetic throughout the proof with zero floating-point arithmetic
and zero numerical tolerances; 70-digit decimal.Decimal is used only to print
Theta(L).

For each certificate JSON, this script independently verifies:
  1. Positive-definiteness (1 + n*c > 0), exact Gram determinant
     det(G) = (1 + n*c) / m^2, and exact coordinate metric matrix Q = I + c*J.
  2. Exact integer-scaled reconstruction of the affine Weyl tube constraints
     and the staircase bank V_bank for T in [T_min, T_max], k in {0, ..., m-1}.
  3. Exact canonicality canon(rep) == rep and uniqueness of every listed
     orbit representative, plus exact match against listed orbits_r2.
  4. Exact feasibility, full rank D = n + 1, exact tangent-cone extreme ray
     enumeration (Bareiss fraction-free inversion with direct A*r = -alpha*e_c
     certificate for simple vertices; exact integer Motzkin-Burger double
     description for non-simple vertices), and exact edge closure:
       - every non-vertical extreme ray hits a G-image of a listed orbit,
       - exact Fraction equality endpoint_R2 == listed_orbit_R2,
       - explicit exact-Q finite-bank completeness proof at EVERY vertex AND
         at EVERY edge endpoint BEFORE canonicalization, proving strictly
         Q(x - v) > R^2(x) for every staircase vector outside V_bank (and
         every lattice vector with integer sum outside [T_min, T_max]); by
         the staircase reduction lemma every non-staircase vector is dominated
         on T by its staircase representative, and by affineness of lifted
         halfspaces no outside vector tightens any closed edge.
  5. Exact covering radius squared R^2 = max_i (Q(x_i) - t_i), deepest-hole
     witness consistency, active staircase vectors at the deepest hole, and
     70-digit Chudnovsky-Decimal computation of Theta(L).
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


def quad_Q_frac(x, c_frac):
    s = sum(x)
    return sum(v * v for v in x) + c_frac * s * s


def fmt_dec(f, places=4):
    with decimal.localcontext() as ctx:
        ctx.prec = 30
        d = decimal.Decimal(f.numerator) / decimal.Decimal(f.denominator)
        return f"{d:.{places}f}"


def theta_decimal(n, r2_frac, det_frac, prec=70):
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
        if n % 2 == 0:
            gv = decimal.Decimal(math.factorial(n // 2))
        else:
            k = n // 2
            df = 1
            for j in range(1, 2 * k + 2, 2):
                df *= j
            gv = decimal.Decimal(df) * pi.sqrt() / decimal.Decimal(2 ** (k + 1))
        r2_d = decimal.Decimal(r2_frac.numerator) / decimal.Decimal(r2_frac.denominator)
        det_d = decimal.Decimal(det_frac.numerator) / decimal.Decimal(det_frac.denominator)
        prod = pi * r2_d
        num = (prod ** (n // 2)) if (n % 2 == 0) else ((prod ** (n // 2)) * prod.sqrt())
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


def canon_key_int(Nx, Dy, n, m):
    """Exact canonical representative in G * x under G = (S_n x {+-1}) ltimes Lambda."""
    mDy = m * Dy
    Mx = [m * v for v in Nx]
    best = None
    for sgn in (1, -1):
        base = Mx if sgn == 1 else [-v for v in reversed(Mx)]
        for r in range(n):
            y0 = base[r]
            j = y0 // Dy
            z0 = y0 - j * Dy
            if best is not None and z0 > best[0]:
                continue
            sh = j * Dy
            z = [z0]
            worse = False
            better = (best is None) or (z0 < best[0])
            for i in range(1, n):
                yi = base[r + i] if (r + i < n) else (base[r + i - n] + mDy)
                zi = yi - sh
                z.append(zi)
                if not better:
                    if zi < best[i]:
                        better = True
                    elif zi > best[i]:
                        worse = True
                        break
            if not worse and better:
                best = tuple(z)
    g = math.gcd(mDy, *best)
    return (mDy // g, tuple(v // g for v in best))


def check_bank_completeness_point(sum_Nx, Dy, r2, n, m, p, q, T_min, T_max, label):
    """
    Exact rational proof that NO lattice vector with integer sum T outside
    [T_min, T_max] (and hence NO staircase vector outside V_bank) can achieve
    Q(x - v) <= r2 at point x = Nx / Dy (with sum(x) = sum_Nx / Dy). Every
    non-staircase vector with sum T in [T_min, T_max] is dominated on T_n by
    its staircase representative in V_bank.

    For any v = z + (k/m)*1 in Lambda with sum(z) = T and k in {0, ..., m-1}:
      1. By the Staircase Reduction Lemma on the tube T_n, Q(x - v) >= Q(x - v*(k, T)).
      2. By Cauchy-Schwarz, Q(y) = ||y - (S/n)*1||^2 + ((1 + n*c)/n) * S^2
         >= ((1 + n*c)/n) * S^2, where S = sum(x) - (T + n*k/m).
      3. For T <= T_min - 1 and any k <= m - 1:
           S >= sum(x) - (T_min - 1) - n*(m - 1)/m = Delta_lo.
      4. For T >= T_max + 1 and any k >= 0:
           -S >= (T_max + 1) - sum(x) = Delta_hi.

    Asserts strictly Delta_lo > 0, Delta_hi > 0, and
      ((1 + n*c)/n) * min(Delta_lo, Delta_hi)^2 > r2
    in exact integer/Fraction arithmetic, returning the exact margin.
    """
    # Exact scaled numerators:
    # Delta_lo = A_lo / (m * Dy), where A_lo = m*sum_Nx - Dy*(m*(T_min - 1) + n*(m - 1))
    A_lo = m * sum_Nx - Dy * (m * (T_min - 1) + n * (m - 1))
    if A_lo <= 0:
        raise AssertionError(f"{label}: lower excluded-tail Delta_lo <= 0")
    # Delta_hi = A_hi / (m * Dy), where A_hi = m*(Dy*(T_max + 1) - sum_Nx)
    A_hi = m * (Dy * (T_max + 1) - sum_Nx)
    if A_hi <= 0:
        raise AssertionError(f"{label}: upper excluded-tail Delta_hi <= 0")
    A_min = A_lo if A_lo < A_hi else A_hi
    # Lower bound LB = ((q + n*p) / (n*q)) * (A_min / (m*Dy))^2
    lb_num = (q + n * p) * A_min * A_min
    lb_den = n * q * (m * Dy) * (m * Dy)
    r2_num = r2.numerator
    r2_den = r2.denominator
    if lb_num * r2_den <= r2_num * lb_den:
        raise AssertionError(
            f"{label}: finite-bank completeness failed: LB={Fraction(lb_num, lb_den)} <= R^2={r2}"
        )
    return Fraction(lb_num, lb_den) - r2


_G = {}


def _init_worker(n, m, p, q, L, T_min, T_max, A_int, b_int, stair_start, bank_compact, orbit_r2_map):
    _G["n"] = n
    _G["m"] = m
    _G["p"] = p
    _G["q"] = q
    _G["L"] = L
    _G["T_min"] = T_min
    _G["T_max"] = T_max
    _G["A_int"] = A_int
    _G["b_int"] = b_int
    _G["stair_start"] = stair_start
    _G["bank_compact"] = bank_compact
    _G["orbit_r2_map"] = orbit_r2_map


def _suffix_sums(vec, n):
    """Return P of length n where P[r] = sum(vec[n - r : n]) for r = 0..n-1, plus total sum S."""
    P = [0] * n
    acc = 0
    for r in range(1, n):
        acc += vec[n - r]
        P[r] = acc
    return P, acc + vec[0]


def _verify_chunk(chunk):
    n = _G["n"]
    m = _G["m"]
    p = _G["p"]
    q = _G["q"]
    L = _G["L"]
    T_min = _G["T_min"]
    T_max = _G["T_max"]
    A_int = _G["A_int"]
    b_int = _G["b_int"]
    stair_start = _G["stair_start"]
    bank_compact = _G["bank_compact"]
    orbit_r2_map = _G["orbit_r2_map"]
    D = n + 1
    M_tot = len(A_int)
    beta = 2 * m * m * q
    edges = 0
    max_deg = 0
    max_r2 = Fraction(-1)
    best_oid = -1
    min_bank_margin = None

    for oid, (D_c, N_c) in chunk:
        # Exact lifting height t_c = max_{v in V_bank} (2<v, x_c>_Q - Q(v))
        P_x, s = _suffix_sums(N_c, n)
        BP_x = [beta * v for v in P_x]
        max_num = None
        for alpha, r_T, bj in bank_compact:
            v = alpha * s + BP_x[r_T] - D_c * bj
            if max_num is None or v > max_num:
                max_num = v
        g_t = math.gcd(abs(max_num), L)
        L_red = L // g_t
        Dy = D_c * L_red
        Ny = [v * L_red for v in N_c] + [max_num // g_t]

        # Exact R^2 = Q(x_c) - t_c and match against listed orbit R^2
        x2 = sum(map(mul, N_c, N_c))
        r2 = Fraction(q * x2 + p * s * s, q * D_c * D_c) - Fraction(Ny[n], Dy)
        listed_r2 = orbit_r2_map[(D_c, N_c)]
        if r2 != listed_r2:
            raise AssertionError(f"Orbit {oid}: computed R^2 {r2} != listed {listed_r2}")
        if r2 > max_r2:
            max_r2 = r2
            best_oid = oid

        # Exact finite-bank completeness proof at vertex
        mg = check_bank_completeness_point(s, D_c, r2, n, m, p, q, T_min, T_max, f"Orbit {oid} vertex")
        if min_bank_margin is None or mg < min_bank_margin:
            min_bank_margin = mg

        # Exact feasibility against ALL tube walls and bank constraints
        s_y = s * L_red
        BP_y = [v * L_red for v in BP_x]
        L_yt = L * Ny[n]
        slacks = [Ny[i + 1] - Ny[i] for i in range(n - 1)]
        slacks.append(Dy - Ny[n - 1] + Ny[0])
        for alpha, r_T, bj in bank_compact:
            slacks.append(Dy * bj - (alpha * s_y + BP_y[r_T] - L_yt))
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
            if all(r_dir[i] == 0 for i in range(n)):
                if r_dir[n] <= 0:
                    raise AssertionError(f"Orbit {oid}: non-upward vertical ray")
                continue
            edges += 1
            best_num = None
            best_den = None
            # Check n tube walls
            for i in range(n - 1):
                au = r_dir[i] - r_dir[i + 1]
                if au > 0:
                    sj = slacks[i]
                    if sj == 0:
                        raise AssertionError(f"Orbit {oid}: active wall violated by ray")
                    if best_num is None or sj * best_den < best_num * au:
                        best_num = sj
                        best_den = au
            au = r_dir[n - 1] - r_dir[0]
            if au > 0:
                sj = slacks[n - 1]
                if sj == 0:
                    raise AssertionError(f"Orbit {oid}: active spread wall violated by ray")
                if best_num is None or sj * best_den < best_num * au:
                    best_num = sj
                    best_den = au
            # Check all bank constraints using exact staircase decomposition
            P_r, s_r = _suffix_sums(r_dir, n)
            BP_r = [beta * v for v in P_r]
            neg_L_rt = -L * r_dir[n]
            j = stair_start
            for alpha, r_T, _bj in bank_compact:
                au = alpha * s_r + BP_r[r_T] + neg_L_rt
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
            Nx_nxt = [bd * Ny[i] + bn * r_dir[i] for i in range(n)]
            Nt_nxt = bd * Ny[n] + bn * r_dir[n]

            # Reduce exact endpoint (Nx_nxt, Nt_nxt, Dy_nxt) before squaring
            g_ep = math.gcd(Dy_nxt, Nt_nxt, *Nx_nxt)
            if g_ep > 1:
                Dy_nxt //= g_ep
                Nt_nxt //= g_ep
                Nx_nxt = [v // g_ep for v in Nx_nxt]

            # Exact endpoint R^2 = Q(x_nxt) - t_nxt BEFORE canonicalization
            for i in range(n - 1):
                if Nx_nxt[i] > Nx_nxt[i + 1]:
                    raise AssertionError(f"Orbit {oid}: edge endpoint violates tube ordering wall")
            if Nx_nxt[n - 1] - Nx_nxt[0] > Dy_nxt:
                raise AssertionError(f"Orbit {oid}: edge endpoint violates tube spread wall")
            s_nxt = sum(Nx_nxt)
            x2_nxt = sum(map(mul, Nx_nxt, Nx_nxt))
            endpoint_r2 = Fraction(q * x2_nxt + p * s_nxt * s_nxt, q * Dy_nxt * Dy_nxt) - Fraction(Nt_nxt, Dy_nxt)

            # Exact finite-bank completeness proof at edge endpoint BEFORE canonicalization:
            # Strict Q(x_nxt - v) > endpoint_r2 for all staircase vectors outside V_bank
            # (and all vectors with sum outside [T_min, T_max]); non-staircase vectors
            # are dominated on T_n by their staircase representatives. Together with
            # strictness at y, affineness of h_v proves h_v > 0 along the entire closed edge.
            mg_ep = check_bank_completeness_point(
                s_nxt, Dy_nxt, endpoint_r2, n, m, p, q, T_min, T_max, f"Orbit {oid} edge endpoint"
            )
            if mg_ep < min_bank_margin:
                min_bank_margin = mg_ep

            # Canonicalize endpoint and verify membership + exact Fraction R^2 identity
            k_nxt = canon_key_int(Nx_nxt, Dy_nxt, n, m)
            if k_nxt not in orbit_r2_map:
                raise AssertionError(f"Orbit {oid}: escaped edge to unlisted orbit")
            target_r2 = orbit_r2_map[k_nxt]
            if endpoint_r2 != target_r2:
                raise AssertionError(
                    f"Orbit {oid}: endpoint R^2 {endpoint_r2} != canonical orbit R^2 {target_r2}"
                )

    return edges, max_deg, max_r2, best_oid, min_bank_margin


def verify_file(path, n_workers=4):
    t0 = time.time()
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    assert cert.get("family") == "L_{n,m}(c)", f"Unexpected family in {path}: {cert.get('family')}"
    n = int(cert["n"])
    m = int(cert["m"])
    c_frac = Fraction(cert["c"])
    p, q = c_frac.numerator, c_frac.denominator
    D = n + 1

    # Axiom 1: Positive-definiteness, det(G), and coordinate metric matrix Q
    assert n >= 2 and m >= 1, "Invalid dimension or glue index"
    assert 1 + n * c_frac > 0, "Quadratic form Q is not positive definite"
    det_g = (1 + n * c_frac) / Fraction(m * m)
    assert det_g == Fraction(cert["det_gram"]), f"det(G) mismatch: {det_g} != {cert['det_gram']}"
    if "gram_matrix_Q" in cert:
        # Basis of L_{n,m}(c): b_0 = e_0, ..., b_{n-2} = e_{n-2}, b_{n-1} = (1/m)*1
        gm = cert["gram_matrix_Q"]
        assert len(gm) == n and all(len(row) == n for row in gm), "gram_matrix_Q shape mismatch"
        g_cross = (1 + n * c_frac) / Fraction(m)
        g_last = Fraction(n) * (1 + n * c_frac) / Fraction(m * m)
        for i in range(n):
            for j in range(n):
                if i == n - 1 and j == n - 1:
                    expected = g_last
                elif i == n - 1 or j == n - 1:
                    expected = g_cross
                else:
                    expected = c_frac + (1 if i == j else 0)
                assert Fraction(gm[i][j]) == expected, f"gram_matrix_Q[{i}][{j}] mismatch"

    # Axiom 2: Independent integer-scaled affine Weyl tube and staircase bank
    if "T_range" in cert:
        T_min, T_max = int(cert["T_range"][0]), int(cert["T_range"][1])
    else:
        T_min, T_max = (-2 * n, 2 * n + 2) if c_frac >= 0 else (-3 * n, 3 * n + 2)
    assert T_min < T_max, "Invalid T_range"

    L = m * m * q
    A_int, b_int = [], []
    for i in range(n - 1):
        row = [0] * D
        row[i] = 1
        row[i + 1] = -1
        A_int.append(row)
        b_int.append(0)
    row = [0] * D
    row[n - 1] = 1
    row[0] = -1
    A_int.append(row)
    b_int.append(1)
    stair_start = len(A_int)
    beta = 2 * m * m * q
    bank_compact = []
    for k in range(m):
        for T in range(T_min, T_max + 1):
            q_T, r_T = divmod(T, n)
            z = staircase_int(n, T)
            u = [m * zi + k for zi in z]
            U = sum(u)
            u2 = sum(ui * ui for ui in u)
            row_a = [2 * m * (q * ui + p * U) for ui in u] + [-L]
            bj = q * u2 + p * U * U
            alpha = 2 * m * (q * (m * q_T + k) + p * U)
            # Self-check exact algebraic identity of compact staircase row
            assert all(row_a[i] == (alpha + beta if i >= n - r_T else alpha) for i in range(n))
            A_int.append(row_a)
            b_int.append(bj)
            bank_compact.append((alpha, r_T, bj))

    # Axiom 3: Parse all listed orbit representatives and verify exact canonicality
    orbits_x = cert["orbits_x"]
    orbits_r2 = cert["orbits_r2"]
    assert len(orbits_x) == int(cert["n_orbits"]) >= 1, "n_orbits mismatch"
    assert len(orbits_r2) == len(orbits_x), "orbits_r2 length mismatch"

    orbits_parsed = []
    orbit_r2_map = {}
    for oid, xs in enumerate(orbits_x):
        assert len(xs) == n, f"Orbit {oid}: wrong dimension"
        xf = [Fraction(s) for s in xs]
        Dy = 1
        for v in xf:
            Dy = math.lcm(Dy, v.denominator)
        Nx = tuple(int(v * Dy) for v in xf)
        g = math.gcd(Dy, *Nx)
        raw_key = (Dy // g, tuple(v // g for v in Nx))
        # Exact canonicality check: assert canon(rep) == rep
        ck = canon_key_int(Nx, Dy, n, m)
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
    best_oid = -1
    min_bank_margin = None

    if len(chunks) == 1:
        _init_worker(n, m, p, q, L, T_min, T_max, A_int, b_int, stair_start, bank_compact, orbit_r2_map)
        tot_edges, max_deg, max_r2, best_oid, min_bank_margin = _verify_chunk(chunks[0])
    else:
        with ProcessPoolExecutor(
            max_workers=len(chunks),
            initializer=_init_worker,
            initargs=(n, m, p, q, L, T_min, T_max, A_int, b_int, stair_start, bank_compact, orbit_r2_map),
        ) as ex:
            for e, md, mr2, bo, mbm in ex.map(_verify_chunk, chunks):
                tot_edges += e
                if md > max_deg:
                    max_deg = md
                if mr2 > max_r2:
                    max_r2 = mr2
                    best_oid = bo
                if min_bank_margin is None or mbm < min_bank_margin:
                    min_bank_margin = mbm

    # Axiom 5: Global maximum R^2, deepest-hole witness, counts, and 70-digit Theta
    assert max_r2 == Fraction(cert["max_r2"]), f"max_r2 mismatch: {max_r2} != {cert['max_r2']}"
    assert tot_edges == int(cert["n_edges_verified"]), f"Edge count mismatch: {tot_edges} != {cert['n_edges_verified']}"
    assert max_deg == int(cert["max_vertex_degree"]), f"Max degree mismatch: {max_deg} != {cert['max_vertex_degree']}"
    deep_oid = int(cert["deepest_orbit_id"])
    assert 0 <= deep_oid < len(orbits_x), "deepest_orbit_id out of range"
    assert [Fraction(s) for s in orbits_x[deep_oid]] == [Fraction(s) for s in cert["deepest_x"]], "deepest_x mismatch"
    assert Fraction(orbits_r2[deep_oid]) == max_r2, "deepest_orbit_id does not attain max_r2"

    if "deepest_active_staircase_vecs" in cert:
        dx = [Fraction(s) for s in cert["deepest_x"]]
        vecs = cert["deepest_active_staircase_vecs"]
        assert len(vecs) >= 1, "Empty deepest_active_staircase_vecs"
        for v_str in vecs:
            vf = [Fraction(s) for s in v_str]
            assert len(vf) == n, "Active vector dimension mismatch"
            mv = [v * m for v in vf]
            assert all(x.denominator == 1 for x in mv), "Active vector not in (1/m)Z^n"
            mv_int = [x.numerator for x in mv]
            k_rem = mv_int[0] % m
            assert all(x % m == k_rem for x in mv_int), "Active vector not in L_{n,m}"
            diff = [dx[i] - vf[i] for i in range(n)]
            assert quad_Q_frac(diff, c_frac) == max_r2, "Active vector distance != max_r2"

    th70 = theta_decimal(n, max_r2, det_g, prec=70)
    assert th70[:60] == cert["theta_exact_60digits"][:60], "Theta 60-digit mismatch"
    dt = time.time() - t0
    print(
        f"PASS [1-block exact Q] {os.path.basename(path)} | L_{n},{m}({c_frac}) | "
        f"{len(orbits_parsed)} orbits | {tot_edges} edges | 0 escaped | "
        f"min_bank_margin={fmt_dec(min_bank_margin)} | "
        f"R^2={max_r2} | Theta={th70[:22]} ({dt:.1f}s)",
        flush=True,
    )
    return {
        "file": os.path.basename(path),
        "n": n,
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
                if hdr.get("family") == "L_{n,m}(c)":
                    targets.append(full)
        else:
            targets.append(p)
    return targets


def main():
    parser = argparse.ArgumentParser(description="Exact rational verifier for 1-block L_{n,m}(c) certificates.")
    parser.add_argument("paths", nargs="+", help="Certificate JSON file(s) or directory containing certificates.")
    parser.add_argument(
        "-w", "--workers", type=int, default=min(4, os.cpu_count() or 1),
        help="Worker processes per certificate (default: min(4, cpu_count)).",
    )
    args = parser.parse_args()
    targets = collect_targets(args.paths)
    if not targets:
        print("No matching 1-block certificates found.", file=sys.stderr)
        sys.exit(1)
    for t in targets:
        verify_file(t, n_workers=args.workers)


if __name__ == "__main__":
    main()
