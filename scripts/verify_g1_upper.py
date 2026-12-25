#!/usr/bin/env python3
"""Exact checks for the Paper 2 upper half m/2 < K < m (v4 candidate).

Self-contained. FLINT nmod_mat for finite-field ranks. SymPy for polynomial
identities and binomial determinants. This script verifies; it does not prove.
"""
import sys
sys.dont_write_bytecode = True

import json
import math
import os
import random
import time

import flint
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()


def pmul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return out


def padd(a, b, p):
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]


def pder(a, p):
    return [(i * a[i]) % p for i in range(1, len(a))] or [0]


def ffm(a, k, p):
    r = 1
    for i in range(k):
        r = r * (a - i) % p
    return r


def build_W(coeffs, m, J, K, p):
    """Stepanov matrix W(f; m, J, K) as in Paper 2, equation (2.1)."""
    f = [c % p for c in coeffs]
    d = len(f) - 1
    fp = pder(f, p)
    fk = [[1]]
    for k in range(1, m):
        fk.append(pmul(fk[-1], f, p))
    H = [[1]]
    for i in range(m - 1):
        t1 = [(-(2 * i + 1) * v) % p for v in pmul(fp, H[i], p)]
        t2 = [(2 * v) % p for v in pmul(f, pder(H[i], p), p)]
        H.append(padd(t1, t2, p))
    offs = [0]
    for k in range(m):
        offs.append(offs[-1] + (J + K - 1 + k * (d - 1)))
    nrows = offs[-1]
    ncols = 2 * J * K
    ent = [[0] * ncols for _ in range(nrows)]
    FH = [[pmul(fk[k - i], H[i], p) for i in range(k + 1)] for k in range(m)]
    for a in range(K):
        for k in range(m):
            PR = None
            if a >= k:
                c_ff = ((1 << k) * ffm(a, k, p)) % p
                PR = [0] * (a - k) + [(c_ff * v) % p for v in fk[k]]
            PS = [0]
            for i in range(k + 1):
                e = a - (k - i)
                if e < 0:
                    continue
                coef = (math.comb(k, i) * ffm(a, k - i, p) * (1 << (k - i))) % p
                prod = FH[k][i]
                PS = padd(PS, [0] * e + [(coef * v) % p for v in prod], p)
            for j in range(J):
                if PR is not None:
                    for idx, val in enumerate(PR):
                        if val:
                            ent[offs[k] + j + idx][j * K + a] = val
                for idx, val in enumerate(PS):
                    if val:
                        ent[offs[k] + j + idx][J * K + j * K + a] = val
    return flint.nmod_mat(ent, p)


def rank_nul(f, m, J, K, p):
    W = build_W(f, m, J, K, p)
    r = int(W.rank())
    return r, 2 * J * K - r


def kernel_vectors(f, m, J, K, p):
    W = build_W(f, m, J, K, p)
    X, nul = W.nullspace()
    vecs = []
    for c in range(nul):
        v = [int(X[i, c]) for i in range(2 * J * K)]
        if any(v):
            vecs.append(v)
    return vecs


def gen_formula(g, m, J, K):
    return m * (J + K) + (g - 1) * m * (m - 1) // 2 + g * (m // 2) - (-(-m // 2))


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def next_primes(n, count):
    out = []
    x = n + 1
    while len(out) < count:
        if is_prime(x):
            out.append(x)
        x += 1
    return out


X = sp.symbols("x")


def sqfree(f, p):
    P = sp.Poly(list(reversed(f)), X, modulus=p)
    return sp.gcd(P, P.diff()).degree() == 0


def vec_to_RS(v, J, K):
    x, t = sp.symbols("x t")
    R = 0
    S = 0
    for j in range(J):
        for a in range(K):
            R += v[j * K + a] * x ** j * t ** a
            S += v[J * K + j * K + a] * x ** j * t ** a
    return sp.expand(R), sp.expand(S)


def in_kernel(f, m, J, K, p, R, S):
    x, t = sp.symbols("x t")
    v = [0] * (2 * J * K)
    PR = sp.Poly(R, x, t, modulus=p)
    PS = sp.Poly(S, x, t, modulus=p)
    for (jx, at), c in PR.terms():
        if jx >= J or at >= K:
            return False, "degree outside box"
        v[jx * K + at] = int(c) % p
    for (jx, at), c in PS.terms():
        if jx >= J or at >= K:
            return False, "degree outside box"
        v[J * K + jx * K + at] = int(c) % p
    W = build_W(f, m, J, K, p)
    col = flint.nmod_mat([[vv] for vv in v], p)
    prod = W * col
    ok = all(int(prod[i, 0]) == 0 for i in range(prod.nrows()))
    return ok, "in kernel" if ok else "not in kernel"


def squared_divides(f, R, S, m, p):
    x, t = sp.symbols("x t")
    N = sp.expand(f * S ** 2 - f.subs(x, t) * R ** 2)
    _, rem = sp.div(sp.Poly(N, t, x, modulus=p), sp.Poly((t - x) ** m, t, x, modulus=p))
    return bool(rem.is_zero)


def sigma_series(f, m, p):
    x, u = sp.symbols("x u")
    fu = sp.expand(f.subs(x, x + u))
    h = []
    for n in range(m):
        hn = sp.expand(fu).coeff(u, n)
        h.append(sp.cancel(hn / f))
    c = [sp.Integer(1)]
    for n in range(1, m):
        s = h[n]
        for k in range(1, n):
            s -= c[k] * c[n - k]
        c.append(sp.cancel(s / 2))
    return c


def type_o_checks(f, R, S, m, p):
    """Return (type O holds, opposite orientation holds)."""
    x, u, t = sp.symbols("x u t")
    c = sigma_series(f, m, p)
    Rp = sp.Poly(sp.expand(R.subs(t, x + u)), u)
    Sp = sp.Poly(sp.expand(S.subs(t, x + u)), u)

    def iszero(e):
        e = sp.together(e)
        num, _den = sp.fraction(e)
        return sp.Poly(sp.expand(num), x, modulus=p).is_zero

    plus = []
    minus = []
    for n in range(m):
        acc = 0
        for i in range(n + 1):
            acc += c[n - i] * Rp.coeff_monomial(u ** i)
        sn = Sp.coeff_monomial(u ** n)
        plus.append(iszero(sp.simplify(acc + sn)))
        minus.append(iszero(sp.simplify(acc - sn)))
    return all(plus), all(minus)


def check_f5():
    x, t = sp.symbols("x t")
    p = 5
    out = {}

    # Note 5, symmetric curve, as printed.
    f1 = x ** 3 + 1
    R_note = t * (x ** 3 + 4) + 2 * x
    S_note = 4 * t + (x ** 4 + 2 * x)
    # README form, equal to Note 5 over F_5.
    R_readme = t * (x ** 3 - 1) + 2 * x
    S_readme = x ** 4 + 2 * x - t

    r4, n4 = rank_nul([1, 0, 0, 1], 3, 4, 2, p)
    r5, n5 = rank_nul([1, 0, 0, 1], 3, 5, 2, p)
    vecs = kernel_vectors([1, 0, 0, 1], 3, 5, 2, p)
    kerR, kerS = vec_to_RS(vecs[0], 5, 2) if vecs else (None, None)

    note_sq = squared_divides(f1, R_note, S_note, 3, p)
    note_o, note_opp = type_o_checks(f1, R_note, S_note, 3, p)
    note_mem, _ = in_kernel([1, 0, 0, 1], 3, 5, 2, p, R_note, S_note)
    flip_mem, _ = in_kernel([1, 0, 0, 1], 3, 5, 2, p, -R_note, S_note)
    flip_o, flip_opp = type_o_checks(f1, -R_note, S_note, 3, p)
    readme_same = sp.Poly(sp.expand(R_note - R_readme), x, t, modulus=p).is_zero and sp.Poly(sp.expand(S_note - S_readme), x, t, modulus=p).is_zero

    # same cell at larger primes
    ranks_other = {}
    for pp in (7, 11, 101):
        rr, nn = rank_nul([1, 0, 0, 1], 3, 5, 2, pp)
        ranks_other[str(pp)] = {"rank": rr, "nullity": nn, "squarefree": sqfree([1, 0, 0, 1], pp)}

    out["x3_plus_1"] = {
        "cell": {"m": 3, "J": 5, "K": 2, "p": 5, "d": 3},
        "J4_rank": r4,
        "J4_nullity": n4,
        "rank": r5,
        "nullity": n5,
        "columns": 20,
        "gen": gen_formula(1, 3, 5, 2),
        "note5_squared_congruence": note_sq,
        "note5_type_O": note_o,
        "note5_opposite_orientation": note_opp,
        "note5_in_kernel_of_W": note_mem,
        "note5_with_R_sign_flipped_in_kernel": flip_mem,
        "note5_with_R_sign_flipped_type_O": flip_o,
        "readme_polynomials_equal_note5_mod_5": bool(readme_same),
        "kernel_vector_R": str(kerR),
        "kernel_vector_S": str(kerS),
        "same_cell_other_primes": ranks_other,
        "J_greater_than_m": True,
    }

    f2 = x ** 3 + x + 1
    R2 = t * (x ** 4 + 2 * x ** 2 + 4 * x + 3) + (x ** 3 + 2 * x ** 2 + 4 * x + 2)
    S2 = t * (3 * x ** 2 + 4 * x + 4) + (x ** 5 + 2 * x ** 2 + 3 * x + 2)
    r5b, n5b = rank_nul([1, 1, 0, 1], 3, 5, 2, p)
    r6, n6 = rank_nul([1, 1, 0, 1], 3, 6, 2, p)
    vecs2 = kernel_vectors([1, 1, 0, 1], 3, 6, 2, p)
    kerR2, kerS2 = vec_to_RS(vecs2[0], 6, 2) if vecs2 else (None, None)
    note_sq2 = squared_divides(f2, R2, S2, 3, p)
    note_o2, note_opp2 = type_o_checks(f2, R2, S2, 3, p)
    note_mem2, _ = in_kernel([1, 1, 0, 1], 3, 6, 2, p, R2, S2)
    flip_mem2, _ = in_kernel([1, 1, 0, 1], 3, 6, 2, p, -R2, S2)
    flip_o2, _ = type_o_checks(f2, -R2, S2, 3, p)
    ranks_other2 = {}
    for pp in (7, 11, 101):
        rr, nn = rank_nul([1, 1, 0, 1], 3, 6, 2, pp)
        ranks_other2[str(pp)] = {"rank": rr, "nullity": nn, "squarefree": sqfree([1, 1, 0, 1], pp)}

    out["x3_plus_x_plus_1"] = {
        "cell": {"m": 3, "J": 6, "K": 2, "p": 5, "d": 3},
        "J5_rank": r5b,
        "J5_nullity": n5b,
        "rank": r6,
        "nullity": n6,
        "columns": 24,
        "gen": gen_formula(1, 3, 6, 2),
        "note5_squared_congruence": note_sq2,
        "note5_type_O": note_o2,
        "note5_opposite_orientation": note_opp2,
        "note5_in_kernel_of_W": note_mem2,
        "note5_with_R_sign_flipped_in_kernel": flip_mem2,
        "note5_with_R_sign_flipped_type_O": flip_o2,
        "kernel_vector_R": str(kerR2),
        "kernel_vector_S": str(kerS2),
        "same_cell_other_primes": ranks_other2,
        "J_greater_than_m": True,
        "rank_equals_gen": r6 == gen_formula(1, 3, 6, 2),
    }
    return out


def check_note4():
    rows = []
    specs = [
        (3, 3, 2, 5, "x^3+x+1", [1, 1, 0, 1], [2, 3, 4, 5, 6]),
        (3, 3, 2, 5, "x^3+1", [1, 0, 0, 1], [2, 3, 4, 5]),
        (3, 5, 3, 7, "x^3+x+1", [1, 1, 0, 1], [2, 3, 4, 5]),
        (5, 5, 3, 7, "x^5+x+1", [1, 1, 0, 0, 0, 1], [2, 3, 4]),
    ]
    for d, m, K, p, name, f, Js in specs:
        g = (d - 1) // 2
        for J in Js:
            r, n = rank_nul(f, m, J, K, p)
            rows.append({
                "d": d, "m": m, "K": K, "p": p, "curve": name, "J": J,
                "rank": r, "nullity": n, "columns": 2 * J * K,
                "gen": gen_formula(g, m, J, K),
                "squarefree": sqfree(f, p),
                "J_le_m": J <= m,
            })
    return rows


def curve_list(d, p, rng):
    out = []
    specials = {
        "x^d+1": [1] + [0] * (d - 1) + [1],
        "x^d+x": [0, 1] + [0] * (d - 2) + [1],
        "x^d+x+1": [1, 1] + [0] * (d - 2) + [1],
    }
    for name, f in specials.items():
        if sqfree(f, p):
            out.append((name, f))
    for s in range(2):
        while True:
            f = [rng.randrange(p) for _ in range(d)] + [1]
            if sqfree(f, p):
                out.append((f"random{s}", f))
                break
    return out


def check_grids():
    rng = random.Random(20261225)
    above = {"checked": 0, "full_column_rank": 0, "drops": []}
    small = {"checked": 0, "full_column_rank": 0, "drops": []}
    largeJ = {"checked": 0, "nonzero_kernel": 0, "below_min_2JK_gen": 0, "equals_min_with_nonzero_kernel": 0, "examples_below_min": []}
    equality_bound = {"checked": 0, "drops_J_le_m": 0, "drops": []}

    for d in (3, 5, 7):
        g = (d - 1) // 2
        for m in range(3, 9):
            for K in range(1, m):
                if 2 * K <= m:
                    continue
                bound = d + 2 * K - 2
                primes_above = next_primes(bound, 2)
                primes_small = [p for p in range(m + 1, bound + 1) if is_prime(p)]
                # include p = bound if prime, inside primes_small
                for p in primes_above:
                    for J in range(1, 16):
                        for name, f in curve_list(d, p, rng):
                            r, n = rank_nul(f, m, J, K, p)
                            cols = 2 * J * K
                            gg = gen_formula(g, m, J, K)
                            if J <= m:
                                above["checked"] += 1
                                if r == cols:
                                    above["full_column_rank"] += 1
                                else:
                                    above["drops"].append({"d": d, "m": m, "J": J, "K": K, "p": p, "curve": name, "rank": r, "nullity": n})
                            else:
                                largeJ["checked"] += 1
                                if n:
                                    largeJ["nonzero_kernel"] += 1
                                if r < min(cols, gg):
                                    largeJ["below_min_2JK_gen"] += 1
                                    if len(largeJ["examples_below_min"]) < 12:
                                        largeJ["examples_below_min"].append({"d": d, "m": m, "J": J, "K": K, "p": p, "curve": name, "rank": r, "nullity": n, "columns": cols, "gen": gg})
                                elif n:
                                    largeJ["equals_min_with_nonzero_kernel"] += 1
                for p in primes_small:
                    for J in range(1, m + 1):
                        for name, f in curve_list(d, p, rng):
                            r, n = rank_nul(f, m, J, K, p)
                            small["checked"] += 1
                            if r == 2 * J * K:
                                small["full_column_rank"] += 1
                            else:
                                small["drops"].append({"d": d, "m": m, "J": J, "K": K, "p": p, "curve": name, "rank": r, "nullity": n, "bound": bound})
                            if p == bound:
                                equality_bound["checked"] += 1
                                if r < 2 * J * K:
                                    equality_bound["drops_J_le_m"] += 1
                                    equality_bound["drops"].append({"d": d, "m": m, "J": J, "K": K, "p": p, "curve": name, "rank": r})
    return above, small, largeJ, equality_bound


def cap_checks():
    beta = sp.symbols("beta")

    def bp(n):
        if n < 0:
            return sp.Integer(0)
        return sp.prod([beta - i for i in range(n)]) / sp.factorial(n)

    def D(N, K):
        if K < 0:
            return sp.Integer(0)
        M = sp.Matrix(N, N, lambda a, j: bp(K + a - j))
        return sp.together(M.det())

    def e(N, K, t):
        if N <= 0 or K <= 0:
            return 0
        if t < -(N - 1) or t > K - 1:
            return 0
        return min(N, K, N + t, K - t)

    def C(N, K):
        if N <= 0 or K <= 0:
            return sp.Integer(1)
        num = sp.prod([sp.factorial(i) for i in range(N)])
        den = sp.prod([sp.factorial(K + i) for i in range(N)])
        return sp.Rational(num, den)

    def P(N, K):
        if N == 0:
            return sp.Integer(1)
        if K < 0:
            return sp.Integer(0)
        if K == 0:
            return sp.Integer(1)
        prod = sp.Integer(1)
        for t in range(-(N - 1), K):
            prod *= (beta - t) ** e(N, K, t)
        return sp.together(C(N, K) * prod)

    formula_ok = 0
    formula_bad = 0
    for N in range(1, 6):
        for K in range(0, 6):
            if sp.simplify(D(N, K) - P(N, K)) == 0:
                formula_ok += 1
            else:
                formula_bad += 1

    cap_ok = 0
    cap_bad = 0
    prime_ok = 0
    prime_bad = 0
    max_prime_seen = []
    for d in (3, 5, 7, 9):
        for m in range(3, 12):
            for K in range(1, m):
                if 2 * K <= m:
                    continue
                s = 2 * K - m
                bval = sp.Rational(d, 2) + s
                N = m - K
                det = sp.together(D(N, K).subs(beta, bval))
                num, den = sp.fraction(det)
                if det == 0:
                    cap_bad += 1
                else:
                    cap_ok += 1
                primes = [int(q) for q in sp.factorint(abs(int(num))) if int(q) != 2]
                mx = max(primes) if primes else 0
                if mx <= d + 2 * K - 2 and all(int(q) == 2 for q in sp.factorint(abs(int(den)))):
                    prime_ok += 1
                else:
                    prime_bad += 1
                    max_prime_seen.append({"d": d, "m": m, "K": K, "max_prime": mx, "bound": d + 2 * K - 2, "den": int(den)})

    # leading binomials: p > d+2m-4 versus p > d+2K-2
    lead_fail_above_K = []
    lead_fail_above_m = []
    for d in range(3, 18, 2):
        for m in range(3, 16):
            for n in range(1, m):
                b = sp.binomial(sp.Rational(d, 2), n)
                num, _den = sp.fraction(b)
                for q in sp.factorint(abs(int(num))):
                    q = int(q)
                    if q > d + 2 * m - 4:
                        lead_fail_above_m.append({"d": d, "m": m, "n": n, "p": q})
            for K in range(1, m):
                if 2 * K <= m:
                    continue
                for n in range(1, m):
                    b = sp.binomial(sp.Rational(d, 2), n)
                    num, _den = sp.fraction(b)
                    for q in sp.factorint(abs(int(num))):
                        q = int(q)
                        if q > d + 2 * K - 2:
                            lead_fail_above_K.append({"d": d, "m": m, "K": K, "n": n, "p": q, "bound_K": d + 2 * K - 2, "bound_m": d + 2 * m - 4})
    return {
        "determinant_formula_matches": formula_ok,
        "determinant_formula_mismatches": formula_bad,
        "cap_determinant_nonzero_over_Q": cap_ok,
        "cap_determinant_zero_over_Q": cap_bad,
        "cap_numerator_primes_le_d_plus_2K_minus_2": prime_ok,
        "cap_prime_failures": prime_bad,
        "cap_prime_failure_examples": max_prime_seen[:8],
        "leading_binomial_vanishes_for_some_prime_gt_d_plus_2K_minus_2": len(lead_fail_above_K),
        "leading_binomial_examples": lead_fail_above_K[:6],
        "leading_binomial_vanishes_for_some_prime_gt_d_plus_2m_minus_4": len(lead_fail_above_m),
    }


def threshold_table():
    rows = []
    for d in (3, 5, 7):
        for m in range(3, 12):
            mu0 = math.ceil((m - 1) / 2)
            for K in range(1, m):
                if 2 * K <= m:
                    continue
                s = 2 * K - m
                if s <= mu0:
                    B = d * (mu0 - s + 1)
                    covered = "bounded J"
                else:
                    B = None
                    covered = "no positive degree lower bound from this count"
                rows.append({
                    "d": d, "m": m, "K": K, "mu0": mu0, "twoK_minus_m": s,
                    "J_threshold_B": B,
                    "covers_all_J_le_m": bool(B is not None and B >= m),
                    "note": covered,
                })
    return rows


def main():
    results = {
        "note": "Exact verification only. Not a hand proof.",
        "f5": check_f5(),
        "note4": check_note4(),
    }
    above, small, largeJ, equality_bound = check_grids()
    results["grid_p_gt_d_plus_2K_minus_2_J_le_m"] = above
    results["grid_m_lt_p_le_d_plus_2K_minus_2_J_le_m"] = small
    results["grid_p_gt_d_plus_2K_minus_2_J_gt_m_up_to_15"] = largeJ
    results["p_equals_d_plus_2K_minus_2_when_prime_J_le_m"] = equality_bound
    results["cap"] = cap_checks()
    results["bounded_J_threshold"] = threshold_table()
    results["elapsed_sec"] = round(time.time() - T0, 3)
    path = os.path.join(HERE, "results_g1_upper.json")
    with open(path, "w") as fp:
        json.dump(results, fp, indent=2)
    print(json.dumps({
        "elapsed_sec": results["elapsed_sec"],
        "f5_x3+1": {k: results["f5"]["x3_plus_1"][k] for k in ("rank", "nullity", "gen", "note5_type_O", "note5_in_kernel_of_W", "note5_with_R_sign_flipped_in_kernel")},
        "f5_x3+x+1": {k: results["f5"]["x3_plus_x_plus_1"][k] for k in ("rank", "nullity", "gen", "note5_type_O", "note5_in_kernel_of_W", "note5_with_R_sign_flipped_in_kernel", "J5_nullity")},
        "above": {k: above[k] for k in ("checked", "full_column_rank")} | {"drops": len(above["drops"])},
        "small": {k: small[k] for k in ("checked", "full_column_rank")} | {"drops": len(small["drops"])},
        "largeJ": {k: largeJ[k] for k in ("checked", "nonzero_kernel", "below_min_2JK_gen", "equals_min_with_nonzero_kernel")},
        "equality": equality_bound,
        "cap": results["cap"],
    }, indent=2))


if __name__ == "__main__":
    main()
