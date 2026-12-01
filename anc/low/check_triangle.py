"""Exact checker 1 (triangle): Bernstein coefficients on the triangle x >= y >= z >= 0 times an eps-interval.

A cleaned-up version of the program that found the result.  For each certificate it builds the 14 polynomial
conditions of Section 7 of the paper with rational coefficients and proves each strict inequality with
integer Bernstein coefficients and exact subdivision.  Every decision uses exact integers or fractions;
there is no floating-point arithmetic and no time limit.  A condition that is not proved within MAXN
triangles counts as a failure.
Usage: check_triangle.py [file with certificates]
"""
import json
import os
import sys
from fractions import Fraction as Fr
from math import comb, factorial, gcd

if not __debug__:
    sys.exit("refusing to run with python -O")

import numpy as np
from sympy import QQ
from sympy.polys.rings import ring

MAXN = 20000
FIRST, LAST = Fr(41, 10), Fr(161, 20)      # the certificates have to cover [FIRST, LAST]


def need(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)


R, x, y, z, e = ring('x,y,z,e', QQ)
half = QQ(1, 2)
Z = R(0)
ONE = R(1)
I4 = range(4)
l = [(x + y + z) * half, (x - y - z) * half, (-x + y - z) * half, (-x - y + z) * half]
r2 = x**2 + y**2 + z**2
f3 = sum((a**3 for a in l), Z)
K = l[0] * l[1] * l[2] * l[3]
need(sum(l, Z) == 0 and sum((a * a for a in l), Z) == r2 and f3 == 3 * x * y * z, "coordinates")

# name in the file -> parity of the exponent of f3
NAMES = [(n, p) for n in ('a', 'b', 'rho', 'tau') for p in range(4)] + [('omega', 0), ('nu', 0)]
PARITY = {(n, p): {'a': (p + 1) % 2, 'b': p % 2, 'rho': p % 2, 'tau': (p + 1) % 2, 'omega': 0, 'nu': 0}[n] for n, p in NAMES}


def pw(a, n):
    return ONE if n == 0 else a**n


def base(nm, p):
    """Contribution of the multiplier name_p = 1: c, symmetrised s, t_l, the forms dg[d] and the matrix g
    (X_i = sum_j g[i][j] h_jji)."""
    kap = [[(l[i] - l[k]) * (e + l[i] * l[k]) for k in I4] for i in I4]
    S = [[Z] * 4 for _ in I4]
    g = [[Z] * 4 for _ in I4]
    D = [[[Z] * 4 for _ in I4] for _ in I4]
    c = Z
    w = lambda i, j, k: Z
    if nm in ('a', 'b'):
        cf = [3 * t**2 if nm == 'a' else -t**3 for t in l]
        S = [[cf[i] * pw(l[k], p) for k in I4] for i in I4]
        if nm == 'a':
            w = lambda i, j, k: 6 * l[i] * pw(l[k], p)
        else:
            w = lambda i, j, k: -(2 * l[i]**2 + l[i] * l[j]) * pw(l[k], p)
        g = [[pw(l[i], p) * cf[j] for j in I4] for i in I4]
        for d in I4:
            dp = [sum((pw(l[i], q) * pw(l[d], p - 1 - q) for q in range(p)), Z) for i in I4]
            D[d] = [[(dp[i] * cf[j] + cf[i] * dp[j]) * half for j in I4] for i in I4]
    elif nm == 'rho':
        S = [[l[i] * pw(l[k], p) for k in I4] for i in I4]
        w = lambda i, j, k: pw(l[k], p)
    elif nm == 'tau':
        S = [[pw(l[k], p) for k in I4] for i in I4]
    elif nm == 'omega':
        w = lambda i, j, k: ONE
        c = -(1 - 4 * e)
    elif nm == 'nu':
        w = lambda i, j, k: (1 - 11 * e) + 3 * (l[i]**2 - 2 * l[i] * l[j])
        c = -QQ(3, 4) * sum((kap[i][k]**2 for i in I4 for k in I4), Z)
    c = c + half * sum((S[i][k] * kap[i][k] for i in I4 for k in I4), Z)
    Ss = [[(S[i][k] + S[k][i]) * half for k in I4] for i in I4]
    t = []
    for m in I4:
        q = [a for a in I4 if a != m]
        t.append(sum((w(i, j, k) for i in q for j in q for k in q if len({i, j, k}) == 3), Z))
    dg = []
    for d in I4:
        co = [w(d, d, d) if i == d else w(i, i, d) + w(i, d, i) + w(d, i, i) for i in I4]
        dg.append([[D[d][i][j] + (co[i] if i == j else Z) for j in I4] for i in I4])
    return c, Ss, t, dg, g


BASE = {n: base(*n) for n in NAMES}
F_POW = [pw(f3, i) for i in range(8)]
K_POW = [pw(K, i) for i in range(8)]


def build(cert):
    C = nu = Z
    S = [[Z] * 4 for _ in I4]
    T = [Z] * 4
    M = [[[Z] * 4 for _ in I4] for _ in I4]
    df = [3 * a**2 for a in l]
    dK = [-a**3 for a in l]
    for key in NAMES:
        c, Ss, t, dg, g = BASE[key]
        phi = pf = pK = Z
        for (i, j), a in cert['mult'][key].items():
            phi += a * F_POW[i] * K_POW[j]
            if i:
                pf += a * i * F_POW[i - 1] * K_POW[j]
            if j:
                pK += a * j * F_POW[i] * K_POW[j - 1]
        C += phi * c
        if key[0] == 'nu':
            nu = phi
        for i in I4:
            T[i] += phi * t[i]
            for k in I4:
                S[i][k] += phi * Ss[i][k]
        dph = [pf * df[a] + pK * dK[a] for a in I4]
        for d in I4:
            for i in I4:
                for j in I4:
                    M[d][i][j] += phi * dg[d][i][j]
                    if key[0] in ('a', 'b'):
                        M[d][i][j] += (dph[i] * g[d][j] + g[d][i] * dph[j]) * half
    return C, S, T, M, nu


def split(p):
    out = {}
    for m, c in p.terms():
        out.setdefault(m[0] + m[1] + m[2], []).append((m, c))
    return {d: R.from_dict(dict(v)) for d, v in out.items()}


def hom(p, D=None, parity=0):
    """Homogenise in (x,y,z) with r2 = 1."""
    s = split(p)
    if not s:
        return Z, (D if D is not None else parity)
    need(all(d % 2 == parity for d in s), "parity in (x,y,z)")
    if D is None:
        D = max(s)
    return sum((q * r2**((D - d) // 2) for d, q in s.items()), Z), D


B = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]


def conditions(cert):
    """List of (name, homogeneous polynomial that has to be < 0, degree in (x,y,z))."""
    C, S, T, M, nu = build(cert)
    res = []
    h, D = hom(-nu)
    res.append(('-nu', h, D))
    for i in I4:
        h, D = hom(T[i])
        res.append(('t%d' % (i + 1), h, D))
    c_, Dc = hom(C)
    n_, Dn = hom(nu)
    Ds = max(max(split(S[i][k]) or {1: 0}) for i in I4 for k in I4)
    sh = [[hom(S[i][k], Ds, 1)[0] for k in I4] for i in I4]
    s2 = sum((sh[i][i]**2 for i in I4), Z) + QQ(1, 3) * sum((sh[i][k]**2 for i in I4 for k in I4 if i != k), Z)
    DD = max(Dc + Dn, 2 * Ds)
    res.append(('cone', 4 * c_ * n_ * r2**((DD - Dc - Dn) // 2) + s2 * r2**((DD - 2 * Ds) // 2), DD))
    V = [x, y, z]
    for d in I4:
        N = [[sum((M[d][i][j] * (B[i][a] * B[j][b]) for i in I4 for j in I4), Z) * QQ(1, 4) for b in range(3)] for a in range(3)]
        Dm = max(max(split(N[a][b]) or {0: 0}) for a in range(3) for b in range(3))
        N = [[hom(N[a][b], Dm)[0] for b in range(3)] for a in range(3)]
        need(all(N[a][b] == N[b][a] for a in range(3) for b in range(3)), "symmetry")
        e1 = r2 * (N[0][0] + N[1][1] + N[2][2]) - sum((V[a] * V[b] * N[a][b] for a in range(3) for b in range(3)), Z)
        res.append(('trace%d' % (d + 1), e1, Dm + 2))

        def cof(a, b):
            p = [i for i in range(3) if i != a]
            q = [i for i in range(3) if i != b]
            return (N[p[0]][q[0]] * N[p[1]][q[1]] - N[p[0]][q[1]] * N[p[1]][q[0]]) * (1 if (a + b) % 2 == 0 else -1)
        e2 = sum((V[a] * V[b] * cof(a, b) for a in range(3) for b in range(3)), Z)
        res.append(('-det%d' % (d + 1), -e2, 2 * Dm + 2))
    return res


def bernstein(p, D, e1, e2):
    """x=a+b+c, y=b+c, z=c (vertices (1,0,0), (1,1,0), (1,1,1)); eps in [e1,e2].
    Returns the integer array [m, i, j] of the Bernstein coefficients (b-exponent i, c-exponent j),
    times one positive common factor."""
    E = max(m[3] for m in p.monoms())
    co = {}
    for (i, j, k, m), c in p.terms():
        co.setdefault(m, {})[(i, j, k)] = Fr(int(c.numerator), int(c.denominator))
    out = [[[Fr(0)] * (D + 1) for _ in range(D + 1)] for _ in range(E + 1)]
    for m, dct in co.items():
        for (i, j, k), c in dct.items():
            for u in range(i + 1):                 # (a+b+c)^i = sum C(i,u) a^(i-u) (b+c)^u
                cu = c * comb(i, u)
                n = u + j
                for v in range(n + 1):             # (b+c)^n = sum C(n,v) b^(n-v) c^v
                    out[m][n - v][v + k] += cu * comb(n, v)
    for m in range(E + 1):
        for i in range(D + 1):
            for j in range(D + 1 - i):
                out[m][i][j] /= Fr(factorial(D), factorial(i) * factorial(j) * factorial(D - i - j))
    L = e2 - e1                                    # eps = e1 + L s, power basis -> Bernstein basis in s
    loc = [[[sum(out[m][i][j] * comb(m, k) * e1**(m - k) * L**k for m in range(k, E + 1)) for j in range(D + 1)] for i in range(D + 1)] for k in range(E + 1)]
    ber = [[[sum(Fr(comb(s, k), comb(E, k)) * loc[k][i][j] for k in range(s + 1)) for j in range(D + 1)] for i in range(D + 1)] for s in range(E + 1)]
    den = 1
    for s in range(E + 1):
        for i in range(D + 1):
            for j in range(D + 1 - i):
                q = ber[s][i][j].denominator
                den = den * q // gcd(den, q)
    A = np.empty((E + 1, D + 1, D + 1), dtype=object)
    A[:] = 0
    for s in range(E + 1):
        for i in range(D + 1):
            for j in range(D + 1 - i):
                A[s, i, j] = int(ber[s][i][j] * den)
    return [np.array(A[:, :D - k + 1, k]) for k in range(D + 1)]      # T[k][:, i]: exponents c^k, b^i


def bisect_ab(T, D):
    """Split the edge from vertex a to vertex b at its midpoint.  All coefficients are scaled by 2^D."""
    lft, rgt = [], []
    for k, row in enumerate(T):
        n = D - k
        cur = row
        lf = [None] * (n + 1)
        rg = [None] * (n + 1)
        for s in range(n + 1):                     # cur = the values of level s times 2^s
            lf[s] = cur[:, 0] * (1 << (n - s))
            rg[n - s] = cur[:, -1] * (1 << (n - s))
            if s < n:
                cur = cur[:, :-1] + cur[:, 1:]
        lft.append(np.stack(lf, 1) * (1 << k))
        rgt.append(np.stack(rg, 1) * (1 << k))
    return lft, rgt


def rotate(T, D):
    """Relabel the vertices (a,b,c) -> (b,c,a)."""
    E = T[0].shape[0]
    N = []
    for k in range(D + 1):
        a = np.empty((E, D - k + 1), dtype=object)
        for i in range(D - k + 1):
            a[:, i] = T[i][:, D - k - i]
        N.append(a)
    return N


def prove(p, D, e1, e2, maxn=MAXN):
    """Return (True, triangles, depth) if p < 0 on the whole cell is proved."""
    if not p:
        return False, 0, 0
    stack = [(bernstein(p, D, e1, e2), 0)]
    n = md = 0
    while stack:
        T, dp = stack.pop()
        n += 1
        md = max(md, dp)
        if all((r < 0).all() for r in T):
            continue
        corners = [T[0][s, i] for s in (0, -1) for i in (0, -1)] + [T[D][s, 0] for s in (0, -1)]
        if any(v >= 0 for v in corners) or n >= maxn:      # the values at the corners are exact
            return False, n, md
        a, b = bisect_ab(T, D)
        stack += [(rotate(a, D), dp + 1), (rotate(b, D), dp + 1)]
    return True, n, md


def load(path):
    with open(path) as fh:
        data = json.load(fh, parse_float=lambda s: need(False, "floating-point number in the file"))
    out = []
    for k, c in enumerate(data['certificates']):
        need(c['id'] == k + 1, "numbering")
        mult = {n: {} for n in NAMES}
        for n, p, i, j, v in c['coefficients']:
            need((n, p) in mult and (i, j) not in mult[n, p], "unknown or repeated coefficient")
            need(i >= 0 and j >= 0 and i + j <= c['degree'] and i % 2 == PARITY[n, p], "degree or parity")
            num, den = v.split('/')
            q = Fr(int(num), int(den))
            mult[n, p][i, j] = QQ(q.numerator, q.denominator)
        lo, hi = (Fr(*map(int, v.split('/'))) for v in c['S_interval'])
        need(4 < lo < hi, "interval")
        out.append(dict(id=c['id'], lo=lo, hi=hi, degree=c['degree'], mult=mult))
    return out


def coverage(certs):
    need(certs[0]['lo'] <= FIRST and certs[-1]['hi'] >= LAST, "end points")
    for a, b in zip(certs, certs[1:]):
        need(b['lo'] <= a['hi'], "gap after certificate %d" % a['id'])


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.json')
    certs = load(path)
    coverage(certs)
    print("intervals cover [%s, %s] without gaps" % (FIRST, LAST), flush=True)
    good = 0
    for c in certs:
        cond = conditions(c)
        need(len(cond) == 14, "14 conditions")
        info = []
        for nm, p, D in cond:
            need(all(m[0] + m[1] + m[2] == D for m in p.monoms()), "homogeneity")
            ok, n, md = prove(p, D, 1 / c['hi'], 1 / c['lo'])
            need(ok is True, "certificate %d, condition %s" % (c['id'], nm))
            good += 1
            info.append("%s:%d/%d" % (nm, n, md))
        print("certificate %2d  S in [%s, %s]  degree %d  PROVED (14 of 14)  triangles/depth " % (c['id'], c['lo'], c['hi'], c['degree']) + " ".join(info), flush=True)
    need(good == 14 * len(certs), "count")
    print("ALL %d CONDITIONS OF %d CERTIFICATES PROVED (exact integer arithmetic)" % (good, len(certs)))


if __name__ == '__main__':
    main()
