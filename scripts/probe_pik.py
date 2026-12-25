import json, time
from math import comb

t0 = time.time()
P = 101

def p_trim(a):
    while a and a[-1] % P == 0:
        a.pop()
    return a

def p_add(a, b):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % P for i in range(n)]
    return p_trim(out)

def p_sub(a, b):
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P for i in range(n)]
    return p_trim(out)

def p_mul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % P
    return p_trim(out)

def p_scale(a, c):
    c %= P
    if c == 0 or not a:
        return []
    return p_trim([(x * c) % P for x in a])

def p_pow(a, e):
    res = [1]
    base = list(a)
    while e > 0:
        if e & 1:
            res = p_mul(res, base)
        base = p_mul(base, base)
        e >>= 1
    return res

def p_shift(a, k):
    return [] if not a else [0] * k + list(a)

def p_deriv(a):
    return p_trim([(a[i] * i) % P for i in range(1, len(a))])

def sigma_numerators(f, m):
    T = []
    cur = list(f)
    fact = 1
    for r in range(m):
        if r == 0:
            T.append(cur)
        else:
            cur = p_deriv(cur)
            fact = (fact * r) % P
            T.append(p_scale(cur, pow(fact, P - 2, P)))
    N = [[1]]
    inv2 = pow(2, P - 2, P)
    for n in range(1, m):
        rhs = p_mul(p_pow(f, n - 1), T[n])
        for a in range(1, n):
            rhs = p_sub(rhs, p_mul(N[a], N[n - a]))
        N.append(p_scale(rhs, inv2))
    return N

def rank_mod_p(rows, ncols):
    mat = [list(r) for r in rows if any(r)]
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][c] % P != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], P - 2, P)
        mat[r] = [(x * inv) % P for x in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                row_r = mat[r]
                mat[i] = [(mat[i][j] - fac * row_r[j]) % P for j in range(ncols)]
        r += 1
    return r

def nullspace_dim(rows, ncols):
    return ncols - rank_mod_p(rows, ncols)

def run_case(g, m, J, K, f_coeffs):
    f = p_trim([c % P for c in f_coeffs])
    d = len(f) - 1
    N = sigma_numerators(f, m)
    f_pows = [p_pow(f, k) for k in range(m)]

    r_degs = [J + K - 2 - i for i in range(K)]
    s_degs = [J + K - 2 - k for k in range(K)]

    # Version A: diagonal R_i (deg <= J+K-2-i) + diagonal S_k (deg <= J+K-2-k)
    r_offsets, tot_r = [], 0
    for deg in r_degs:
        r_offsets.append(tot_r)
        tot_r += deg + 1
    s_offsets, tot_s = [], 0
    for deg in s_degs:
        s_offsets.append(tot_r + tot_s)
        tot_s += deg + 1
    ncols_A = tot_r + tot_s

    rows_A = []
    for k in range(m):
        eq_polys = [None] * ncols_A
        for i in range(min(k + 1, K)):
            mult = p_mul(f_pows[i], N[k - i])
            base = r_offsets[i]
            for c in range(r_degs[i] + 1):
                eq_polys[base + c] = p_shift(mult, c)
        if k < K:
            fk = f_pows[k]
            base = s_offsets[k]
            for c in range(s_degs[k] + 1):
                eq_polys[base + c] = p_shift(fk, c)
        max_len = max((len(p) for p in eq_polys if p), default=0)
        for deg_idx in range(max_len):
            row = [0] * ncols_A
            for col, p in enumerate(eq_polys):
                if p and deg_idx < len(p):
                    row[col] = p[deg_idx]
            rows_A.append(row)
    ker_A = nullspace_dim(rows_A, ncols_A)

    # Version A2: bivariate R(x,t) (deg_x<J, deg_t<K) + diagonal S_k (deg <= J+K-2-k)
    ncols_A2 = J * K + tot_s
    s2_offsets = [J * K + (off - tot_r) for off in s_offsets]
    rows_A2 = []
    for k in range(m):
        eq_polys = [None] * ncols_A2
        for j in range(J):
            for td in range(K):
                col = j * K + td
                acc = []
                for i in range(min(k + 1, td + 1)):
                    coeff = comb(td, i) % P
                    term = p_shift(p_scale(p_mul(f_pows[i], N[k - i]), coeff), j + td - i)
                    acc = p_add(acc, term)
                eq_polys[col] = acc
        if k < K:
            fk = f_pows[k]
            base = s2_offsets[k]
            for c in range(s_degs[k] + 1):
                eq_polys[base + c] = p_shift(fk, c)
        max_len = max((len(p) for p in eq_polys if p), default=0)
        for deg_idx in range(max_len):
            row = [0] * ncols_A2
            for col, p in enumerate(eq_polys):
                if p and deg_idx < len(p):
                    row[col] = p[deg_idx]
            rows_A2.append(row)
    ker_A2 = nullspace_dim(rows_A2, ncols_A2)

    # Version B: bivariate R(x,t) AND bivariate S(x,t)
    ncols_B = 2 * J * K
    rows_B = []
    for k in range(m):
        eq_polys = [None] * ncols_B
        for j in range(J):
            for td in range(K):
                col_r = j * K + td
                acc = []
                for i in range(min(k + 1, td + 1)):
                    coeff = comb(td, i) % P
                    acc = p_add(acc, p_shift(p_scale(p_mul(f_pows[i], N[k - i]), coeff), j + td - i))
                eq_polys[col_r] = acc
                if k <= td:
                    col_s = J * K + j * K + td
                    coeff = comb(td, k) % P
                    eq_polys[col_s] = p_shift(p_scale(f_pows[k], coeff), j + td - k)
        max_len = max((len(p) for p in eq_polys if p), default=0)
        for deg_idx in range(max_len):
            row = [0] * ncols_B
            for col, p in enumerate(eq_polys):
                if p and deg_idx < len(p):
                    row[col] = p[deg_idx]
            rows_B.append(row)
    ker_B = nullspace_dim(rows_B, ncols_B)

    return {
        "g": g, "d": d, "m": m, "J": J, "K": K,
        "vars_A": ncols_A, "ker_A_diagR_diagS": ker_A,
        "vars_A2": ncols_A2, "ker_A2_bivR_diagS": ker_A2,
        "vars_B": ncols_B, "ker_B_bivR_bivS": ker_B,
    }

cases = [
    (1, 3, 2, 2, [7, 2, 0, 1]),
    (1, 3, 3, 2, [7, 2, 0, 1]),
    (1, 3, 4, 2, [7, 2, 0, 1]),
    (1, 4, 3, 3, [7, 2, 0, 1]),
    (1, 4, 4, 3, [7, 2, 0, 1]),
    (1, 5, 4, 4, [7, 2, 0, 1]),
    (2, 3, 2, 2, [5, 2, 3, 0, 0, 1]),
    (2, 4, 3, 3, [5, 2, 3, 0, 0, 1]),
    (2, 5, 4, 3, [5, 2, 3, 0, 0, 1]),
]

results = [run_case(*c) for c in cases]
out = {"p": P, "elapsed_sec": round(time.time() - t0, 3), "results": results}
with open("/workspace/working-set/explore/paper2-g1-pik-probe-2026-12-24/results.json", "w") as fp:
    json.dump(out, fp, indent=2)
print(json.dumps(out, indent=2))
