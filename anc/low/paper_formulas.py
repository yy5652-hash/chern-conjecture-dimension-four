"""The formulas of Section 6 of the paper, written for elements of any commutative ring.

Used by check_symbolic.py and check_examples.py.  The two certificate checkers do not import this file.
lam     : list of four ring elements (the principal curvatures, with sum 0 and sum of squares 1)
eps     : ring element (the curvature of the ambient sphere)
val     : dict with lists a, b, rho, tau of four ring elements, and ring elements omega, nu
df, dK  : dict with lists a, b: the partial derivatives of the multipliers with respect to f3 and K
zero    : the zero of the ring
"""
from fractions import Fraction
from itertools import permutations

R4 = range(4)


def total(items, zero):
    s = zero
    for t in items:
        s = s + t
    return s


def power(a, n, one):
    r = one
    for _ in range(n):
        r = r * a
    return r


def formulas(lam, eps, val, df, dK, zero, one, Q=Fraction):
    """Return c, s (not symmetrised), w (function), t (list) and M (list of four 4x4 matrices)."""
    half = Q(1, 2)
    ev = lambda co, k: total((co[p] * power(lam[k], p, one) for p in R4), zero)
    Pa = [ev(val['a'], k) for k in R4]
    Pb = [ev(val['b'], k) for k in R4]
    Pr = [ev(val['rho'], k) for k in R4]
    Pt = [ev(val['tau'], k) for k in R4]
    om, nu = val['omega'], val['nu']
    kap = [[(lam[i] - lam[k]) * (eps + lam[i] * lam[k]) for k in R4] for i in R4]
    s = [[lam[i] * lam[i] * Pa[k] * 3 - lam[i] * lam[i] * lam[i] * Pb[k] + lam[i] * Pr[k] + Pt[k] for k in R4] for i in R4]

    def w(i, j, k):
        return (om + nu * (one - eps * 11 + lam[i] * lam[i] * 3 - lam[i] * lam[j] * 6) + Pr[k]
                + lam[i] * Pa[k] * 6 - (lam[i] * lam[i] * 2 + lam[i] * lam[j]) * Pb[k])

    c = zero - om * (one - eps * 4)
    for i in R4:
        for k in R4:
            c = c - nu * kap[i][k] * kap[i][k] * Q(3, 4) + s[i][k] * kap[i][k] * half
    t = []
    for l in R4:
        rest = [i for i in R4 if i != l]
        t.append(total((w(*q) for q in permutations(rest)), zero))
    u = [lam[i] * lam[i] * 3 for i in R4]                    # grad f3 = u.v_d
    v = [zero - lam[i] * lam[i] * lam[i] for i in R4]        # grad K = v.v_d
    M = []
    for d in R4:
        Dp = lambda p, i: total((power(lam[i], q, one) * power(lam[d], p - 1 - q, one) for q in range(p)), zero)
        da = [total((val['a'][p] * Dp(p, i) for p in range(1, 4)), zero) for i in R4]
        db = [total((val['b'][p] * Dp(p, i) for p in range(1, 4)), zero) for i in R4]
        aF, aK, bF, bK = ev(df['a'], d), ev(dK['a'], d), ev(df['b'], d), ev(dK['b'], d)
        m = [w(d, d, d) if i == d else w(i, i, d) + w(i, d, i) + w(d, i, i) for i in R4]
        Md = [[aF * u[i] * u[j] + bK * v[i] * v[j] + (aK + bF) * (u[i] * v[j] + v[i] * u[j]) * half
               + (da[i] * u[j] + u[i] * da[j] + db[i] * v[j] + v[i] * db[j]) * half
               + (m[i] if i == j else zero) for j in R4] for i in R4]
        M.append(Md)
    return c, s, w, t, M, kap, u, v
