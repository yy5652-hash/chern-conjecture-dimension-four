"""Exact checker 2 (box): tensor-product Bernstein coefficients in the coordinates x=1, y=u, z=uv, eps=e0+(e1-e0)w.

Written by the Claude referee (Anthropic's Claude) during the review, from its own derivation of the formulas.
The only choice it took from the first program is the form of B1 that enters Theta, see the section on the reviews in the paper.
For this package, only the following was changed: the input format, explicit failure instead of assertions,
no time limit, the coverage check, and the choice of the axis to split, which now uses exact integers too.
The builder, the coordinates and the Bernstein method are those of the referee.
This file imports nothing from the other programs.  There is no floating-point arithmetic.
Usage: check_box.py [file with certificates]
"""
import itertools
import json
import os
import sys
from fractions import Fraction as F
from math import comb, gcd

if not __debug__:
    sys.exit("refusing to run with python -O")

import numpy as np
from flint import Ordering, fmpq, fmpq_mpoly_ctx

MAXBOX = 20000

ctx = fmpq_mpoly_ctx.get(('x', 'y', 'z', 'e'), Ordering.lex)
X, Y, Z, E = ctx.gens()
ONE = ctx.constant(fmpq(1))
ZERO = ctx.constant(fmpq(0))


def fail(msg):
    print("FAILED: " + msg)
    sys.exit(1)


def q(a):
    a = F(a)
    return fmpq(a.numerator, a.denominator)


half = fmpq(1, 2)
U = [(1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]


def conditions(cert):
    """cert: omega, nu: dict {(m,n): Fraction}; a, b, rho, tau: lists of 4 such dicts.
    Returns a dict name -> polynomial; every polynomial has to be > 0."""
    L = [half * (U[0][i] * X + U[1][i] * Y + U[2][i] * Z) for i in range(4)]
    f3 = sum((l**3 for l in L), ZERO)
    K = L[0] * L[1] * L[2] * L[3]
    Lp = [[l**p for p in range(4)] for l in L]
    f3p = [ONE]
    Kp = [ONE]
    for _ in range(8):
        f3p.append(f3p[-1] * f3)
        Kp.append(Kp[-1] * K)

    def ev(po):
        return sum((q(c) * f3p[m] * Kp[n] for (m, n), c in po.items()), ZERO)

    def dF(po):
        return sum((q(c * m) * f3p[m - 1] * Kp[n] for (m, n), c in po.items() if m), ZERO)

    def dK(po):
        return sum((q(c * n) * f3p[m] * Kp[n - 1] for (m, n), c in po.items() if n), ZERO)
    om, nu = ev(cert['omega']), ev(cert['nu'])
    a = [ev(t) for t in cert['a']]
    b = [ev(t) for t in cert['b']]
    rho = [ev(t) for t in cert['rho']]
    tau = [ev(t) for t in cert['tau']]
    P = lambda co, k: sum((co[p] * Lp[k][p] for p in range(4)), ZERO)
    ak = [P(a, k) for k in range(4)]
    bk = [P(b, k) for k in range(4)]
    rk = [P(rho, k) for k in range(4)]
    tk = [P(tau, k) for k in range(4)]
    kap = [[(L[i] - L[k]) * (E + L[i] * L[k]) for k in range(4)] for i in range(4)]
    s = [[3 * ak[k] * Lp[i][2] - bk[k] * Lp[i][3] + rk[k] * L[i] + tk[k] for k in range(4)] for i in range(4)]
    sh = [[half * (s[i][k] + s[k][i]) for k in range(4)] for i in range(4)]
    c = -om * (1 - 4 * E)
    nug = nu * (1 - 11 * E)
    for i in range(4):
        for k in range(4):
            c = c - fmpq(3, 4) * nu * kap[i][k]**2 + half * s[i][k] * kap[i][k]
    cone = 4 * nu * c
    for i in range(4):
        for k in range(4):
            cone = cone + (sh[i][k]**2 if i == k else fmpq(1, 3) * sh[i][k]**2)

    def w(i, j, k):
        return om + nug + 3 * nu * (Lp[i][2] - 2 * L[i] * L[j]) + rk[k] + 6 * ak[k] * L[i] - bk[k] * (2 * Lp[i][2] + L[i] * L[j])
    out = {'nu': nu, 'cone': -cone}
    for l in range(4):
        tri = [i for i in range(4) if i != l]
        out['t%d' % l] = -sum((w(*p) for p in itertools.permutations(tri)), ZERO)
    g = [3 * Lp[i][2] for i in range(4)]
    kk = [-Lp[i][3] for i in range(4)]
    daF = [dF(t) for t in cert['a']]
    daK = [dK(t) for t in cert['a']]
    dbF = [dF(t) for t in cert['b']]
    dbK = [dK(t) for t in cert['b']]
    for d in range(4):
        gg = P(daF, d)
        gk = P(daK, d) + P(dbF, d)
        kkc = P(dbK, d)
        M = [[ZERO] * 4 for _ in range(4)]

        def D(p, i):
            return sum((Lp[i][r] * Lp[d][p - 1 - r] for r in range(p)), ZERO)
        DA = [sum((a[p] * D(p, i) for p in range(1, 4)), ZERO) for i in range(4)]
        DB = [sum((b[p] * D(p, i) for p in range(1, 4)), ZERO) for i in range(4)]
        for i in range(4):
            for j in range(4):
                M[i][j] = (gg * g[i] * g[j] + kkc * kk[i] * kk[j] + half * gk * (g[i] * kk[j] + g[j] * kk[i])
                           + half * (DA[i] * g[j] + DA[j] * g[i] + DB[i] * kk[j] + DB[j] * kk[i]))
            M[i][i] = M[i][i] + sum((w(*p) for p in set([(i, i, d), (i, d, i), (d, i, i)])), ZERO)
        B = [[fmpq(1, 4) * sum((M[i][j] * (U[r][i] * U[t][j]) for i in range(4) for j in range(4)), ZERO) for t in range(3)] for r in range(3)]
        R = [X, Y, Z]
        rBr = sum((B[i][j] * R[i] * R[j] for i in range(3) for j in range(3)), ZERO)
        out['tr%d' % d] = -((X**2 + Y**2 + Z**2) * (B[0][0] + B[1][1] + B[2][2]) - rBr)
        adj = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                r = [t for t in range(3) if t != i]
                cc = [t for t in range(3) if t != j]
                adj[i][j] = (-1)**(i + j) * (B[r[0]][cc[0]] * B[r[1]][cc[1]] - B[r[0]][cc[1]] * B[r[1]][cc[0]])
        out['det%d' % d] = sum((adj[i][j] * R[i] * R[j] for i in range(3) for j in range(3)), ZERO)
    return out


def to_box(po, e0, e1):
    """Homogenise with r^2, set x=1, y=u, z=uv, eps=e0+(e1-e0)w; integer power coefficients [u][v][w]
    (times a positive factor)."""
    deg = {}
    for (i, j, k, l), c in po.to_dict().items():
        deg.setdefault(int(i) + int(j) + int(k), {})[(i, j, k, l)] = c
    if not deg:
        fail("zero polynomial")
    D = max(deg)
    if not all((D - t) % 2 == 0 for t in deg):
        fail("mixed parity")
    r2 = X**2 + Y**2 + Z**2
    H = sum((ctx.from_dict(v) * r2**((D - t) // 2) for t, v in deg.items()), ZERO)
    d = {tuple(int(t) for t in key): val for key, val in H.to_dict().items()}
    nu_ = max(j + k for (i, j, k, l) in d)
    nv = max(k for (i, j, k, l) in d)
    nw = max(l for (i, j, k, l) in d)
    den = 1
    for c in d.values():
        den = den * int(c.q) // gcd(den, int(c.q))
    A = np.zeros((nu_ + 1, nv + 1, nw + 1), dtype=object)
    for (i, j, k, l), c in d.items():
        A[j + k, k, l] += int(c.p) * (den // int(c.q))
    h = e1 - e0
    dd = e0.denominator * h.denominator // gcd(e0.denominator, h.denominator)
    E0 = int(e0 * dd)
    H1 = int(h * dd)
    T = np.zeros_like(A)
    for l in range(nw + 1):
        for m in range(l + 1):
            T[:, :, m] += A[:, :, l] * (comb(l, m) * E0**(l - m) * H1**m * dd**(nw - l))
    T = np.array([int(v) for v in T.ravel()], dtype=object).reshape(T.shape)
    return T


def bern(T):
    for ax in range(3):
        n = T.shape[ax] - 1
        lc = 1
        for i in range(n + 1):
            lc = lc * comb(n, i) // gcd(lc, comb(n, i))
        S = np.moveaxis(T, ax, 0)
        R = np.zeros_like(S)
        for j in range(n + 1):
            for i in range(j + 1):
                R[j] = R[j] + S[i] * (comb(j, i) * (lc // comb(n, i)))
        T = np.moveaxis(R, 0, ax)
    return T


def split(T, ax):
    S = np.moveaxis(T, ax, 0)
    n = S.shape[0] - 1
    Lf = np.empty_like(S)
    Rt = np.empty_like(S)
    c = S.copy()
    Lf[0] = c[0] * (1 << n)
    Rt[n] = c[n] * (1 << n)
    for k in range(1, n + 1):
        c = c[:-1] + c[1:]
        Lf[k] = c[0] * (1 << (n - k))
        Rt[n - k] = c[-1] * (1 << (n - k))
    return np.moveaxis(Lf, 0, ax), np.moveaxis(Rt, 0, ax)


def prove_pos(po, e0, e1, maxbox=MAXBOX):
    """Return (True, boxes, depth) if po > 0 on the whole box is proved."""
    stack = [(bern(to_box(po, e0, e1)), 0)]
    n = md = 0
    while stack:
        T, dep = stack.pop()
        n += 1
        md = max(md, dep)
        if T.min() > 0:
            continue
        if any(T[cor] <= 0 for cor in itertools.product((0, -1), repeat=3)) or n >= maxbox:   # corner values are exact
            return False, n, md
        sc = [int(np.abs(np.diff(T, axis=a)).max()) * (T.shape[a] - 1) if T.shape[a] > 1 else 0 for a in range(3)]
        ax = sc.index(max(sc))                   # any choice of the axis is valid
        A, B = split(T, ax)
        stack += [(A, dep + 1), (B, dep + 1)]
    return True, n, md


def load(path):
    def no_float(s):
        fail("floating-point number in the file")
    with open(path) as fh:
        data = json.load(fh, parse_float=no_float)
    parity = dict(a=lambda p: (p + 1) % 2, b=lambda p: p % 2, rho=lambda p: p % 2, tau=lambda p: (p + 1) % 2,
                  omega=lambda p: 0, nu=lambda p: 0)
    out = []
    for c in data['certificates']:
        r = dict(a=[{}, {}, {}, {}], b=[{}, {}, {}, {}], rho=[{}, {}, {}, {}], tau=[{}, {}, {}, {}], omega={}, nu={})
        for n, p, i, j, v in c['coefficients']:
            if n not in parity or i % 2 != parity[n](p) or min(i, j, p) < 0 or p > 3 or i + j > 8:
                fail("bad entry")
            if n in ('omega', 'nu') and p != 0:
                fail("bad entry")
            t = r[n] if n in ('omega', 'nu') else r[n][p]
            if (i, j) in t:
                fail("repeated coefficient")
            t[i, j] = F(v)
        r['S'] = [F(v) for v in c['S_interval']]
        if not 4 < r['S'][0] < r['S'][1]:
            fail("interval")
        out.append(r)
    return out


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.json')
    certs = load(path)
    top = F(41, 10)                              # everything in [41/10, top] is covered so far
    for r in certs:
        if r['S'][0] > top:
            fail("gap at %s" % top)
        top = max(top, r['S'][1])
    if top < F(161, 20):
        fail("the intervals end too early")
    print("every S in [41/10, 161/20] lies in one of the %d intervals" % len(certs), flush=True)
    count = 0
    for ci, r in enumerate(certs, 1):
        info = []
        cond = conditions(r)
        if len(cond) != 14:
            fail("number of conditions")
        for nm, po in cond.items():
            ok, n, md = prove_pos(po, 1 / r['S'][1], 1 / r['S'][0])
            if ok is not True:
                fail("certificate %d, condition %s" % (ci, nm))
            count += 1
            info.append("%s:%d/%d" % (nm, n, md))
        print("certificate %2d  S in [%s, %s]  14 of 14 proved  boxes/depth " % (ci, r['S'][0], r['S'][1]) + " ".join(info), flush=True)
    if count != 14 * len(certs):
        fail("count")
    print("ALL %d CONDITIONS PROVED (exact integer arithmetic)" % count)


if __name__ == '__main__':
    main()
