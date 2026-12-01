"""Exact sanity checks on the known examples (not used by the proof).  No floating-point arithmetic.

Cartan's hypersurface (S=12) is built as the SO(2)xSO(3)-orbit of [[cos t,0,0],[0,sin t,0]], t = pi/8, in the unit
sphere of the real 2x3 matrices.  All numbers lie in Q(c), c = 2 cos(pi/8), c^4 - 4c^2 + 2 = 0.
Clifford hypersurfaces (S=4): principal curvatures 1,1,-1,-1 and 3^(-1/2) (1,1,1,-3).
"""
import itertools as it
import os
import sys
from fractions import Fraction as Fr

if not __debug__:
    sys.exit("refusing to run with python -O")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import check_box as CB
from paper_formulas import formulas

R4 = range(4)


def need(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)
    print("ok   " + msg, flush=True)


def field(minpoly):
    """Q[t]/(minpoly), minpoly monic, given by the lower coefficients."""
    n = len(minpoly)

    class El:
        __slots__ = ('v',)

        def __init__(self, v):
            self.v = tuple(Fr(a) for a in v) + (Fr(0),) * (n - len(v))

        @staticmethod
        def co(o):
            return o if isinstance(o, El) else El([Fr(o)])

        def __add__(self, o):
            return El([a + b for a, b in zip(self.v, El.co(o).v)])
        __radd__ = __add__

        def __neg__(self):
            return El([-a for a in self.v])

        def __sub__(self, o):
            return self + (-El.co(o))

        def __rsub__(self, o):
            return El.co(o) - self

        def __mul__(self, o):
            o = El.co(o)
            p = [Fr(0)] * (2 * n - 1)
            for i, a in enumerate(self.v):
                if a:
                    for j, b in enumerate(o.v):
                        p[i + j] += a * b
            for d in range(2 * n - 2, n - 1, -1):
                a = p[d]
                if a:
                    p[d] = Fr(0)
                    for j, m in enumerate(minpoly):
                        p[d - n + j] -= a * m
            return El(p[:n])
        __rmul__ = __mul__

        def inv(self):
            # solve self * u = 1 by Gaussian elimination
            cols = [(self * El([0] * k + [1])).v for k in range(n)]
            m = [[cols[k][i] for k in range(n)] + [Fr(int(i == 0))] for i in range(n)]
            for k in range(n):
                p = next(i for i in range(k, n) if m[i][k])
                m[k], m[p] = m[p], m[k]
                piv = m[k][k]
                m[k] = [a / piv for a in m[k]]
                for i in range(n):
                    if i != k and m[i][k]:
                        f = m[i][k]
                        m[i] = [a - f * b for a, b in zip(m[i], m[k])]
            return El([m[i][n] for i in range(n)])

        def __truediv__(self, o):
            return self * El.co(o).inv()

        def __eq__(self, o):
            return self.v == El.co(o).v

        def __hash__(self):
            return hash(self.v)
    return El


def tsum(items, zero):
    s = zero
    for t in items:
        s = s + t
    return s


def identities(lam, T, H, eps, El):
    """All pointwise identities of the paper for data (lam, grad h, grad^2 h) with |h|^2 = sig; name -> bool."""
    O, I = El([0]), El([1])
    sig = tsum((a * a for a in lam), O)
    f3 = tsum((a * a * a for a in lam), O)
    dl = lambda i, j: I if i == j else O
    hh = lambda i, j: lam[i] if i == j else O
    Rm = lambda i, j, k, l: eps * (dl(i, k) * dl(j, l) - dl(i, l) * dl(j, k)) + hh(i, k) * hh(j, l) - hh(i, l) * hh(j, k)
    q4 = list(it.product(R4, repeat=4))
    res = {}
    diff = {k: H[k] - H[k[0], k[1], k[3], k[2]] - (lam[k[0]] - lam[k[1]]) * Rm(*k) for k in q4}
    on = lambda k: {k[0], k[1]} == {k[2], k[3]}
    res['Codazzi (grad h symmetric)'] = all(T[k] == T[p] for k in T for p in it.permutations(k))
    res['grad^2 h symmetric in the first three indices'] = all(H[k] == H[p + (k[3],)] for k in q4 for p in it.permutations(k[:3]))
    res['Ricci identities, index type ijij'] = all(diff[k] == O for k in q4 if on(k))
    res['Ricci identities, all other index types'] = all(diff[k] == O for k in q4 if not on(k))
    res['trace identities for grad h'] = all(tsum((T[i, i, k] for i in R4), O) == O and tsum((lam[i] * T[i, i, k] for i in R4), O) == O for k in R4)
    Q = {(k, l): tsum((T[i, j, k] * T[i, j, l] for i in R4 for j in R4), O) for k in R4 for l in R4}
    res['trace identities for grad^2 h'] = all(tsum((H[i, i, k, l] for i in R4), O) == O
                                               and tsum((lam[i] * H[i, i, k, l] for i in R4), O) == -Q[k, l] for k in R4 for l in R4)
    res['Simons: Lap h = (4 eps - |h|^2) h'] = all(tsum((H[i, j, k, k] for k in R4), O) == (eps * 4 - sig) * hh(i, j) for i in R4 for j in R4)
    N = tsum((t * t for t in T.values()), O)
    res['|grad h|^2 = |h|^2 (|h|^2 - 4 eps)'] = N == sig * (sig - eps * 4)
    S1 = lambda f: tsum((f(lam[k[0]], lam[k[1]]) * T[k] * T[k] for k in T), O)
    A, B, E1, E21, E3 = S1(lambda a, b: a * a), S1(lambda a, b: a * b), S1(lambda a, b: a), S1(lambda a, b: a * a * b), S1(lambda a, b: a * a * a)
    H2 = tsum((v * v for v in H.values()), O)
    res['B1'] = H2 == (sig - eps * 11) * N + (A - B * 2) * 3
    Xi = tsum((T[i, j, k] * T[a, b, k] * H[a, b, i, j] for i, j, k, a, b in it.product(R4, repeat=5)), O)
    res['B2'] = tsum((lam[k[3]] * H[k] * H[k] for k in q4), O) - Xi * 3 + (sig + eps) * E1 * 3 - f3 * N + E21 * 6 - E3 * 3 == O
    return res, dict(sig=sig, N=N, H2=H2, A2B=A - B * 2, AB2=A * 2 + B, f3=f3)


def theta_check(name, lam, T, H, eps, El, sgn):
    """Theta = 0 exactly for every certificate; data already scaled to |h| = 1."""
    O, I = El([0]), El([1])
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.json')
    lam = [a * sgn for a in lam]
    T = {k: t * sgn for k, t in T.items()}
    H = {k: t * sgn for k, t in H.items()}
    f3 = tsum((a * a * a for a in lam), O)
    K = lam[0] * lam[1] * lam[2] * lam[3]
    pw = lambda a, n: I if n == 0 else a * pw(a, n - 1)
    for ci, b in enumerate(CB.load(path), 1):
        ev = lambda d: tsum((pw(f3, i) * pw(K, j) * v for (i, j), v in d.items()), O)
        d1 = lambda d: tsum((pw(f3, i - 1) * pw(K, j) * (v * i) for (i, j), v in d.items() if i), O)
        d2 = lambda d: tsum((pw(f3, i) * pw(K, j - 1) * (v * j) for (i, j), v in d.items() if j), O)
        val = {n: [ev(t) for t in b[n]] for n in ('a', 'b', 'rho', 'tau')}
        val['omega'], val['nu'] = ev(b['omega']), ev(b['nu'])
        df = {n: [d1(t) for t in b[n]] for n in ('a', 'b')}
        dK = {n: [d2(t) for t in b[n]] for n in ('a', 'b')}
        c, s, w, t, M, kap, u, v = formulas(lam, eps, val, df, dK, O, I)
        th = c
        for k in it.product(R4, repeat=4):
            U = (H[k] + H[k[0], k[1], k[3], k[2]] + H[k[0], k[3], k[2], k[1]] + H[k[3], k[1], k[2], k[0]]) * Fr(1, 4)
            th = th - val['nu'] * U * U
            if k[0] == k[1] and k[2] == k[3]:
                th = th + (s[k[0]][k[2]] + s[k[2]][k[0]]) * U * Fr(1, 2)
        for l in R4:
            idx = tuple(i for i in R4 if i != l)
            th = th + t[l] * T[idx] * T[idx]
        for d, i, j in it.product(R4, repeat=3):
            th = th + T[i, i, d] * M[d][i][j] * T[j, j, d]
        if not th == O:
            raise SystemExit("FAILED: Theta for certificate %d on %s" % (ci, name))
    need(True, "%s, normal %+d: Theta = 0 exactly for every certificate" % (name, sgn))


def cartan():
    El = field([2, 0, -4, 0])
    O, I = El([0]), El([1])
    c = El([0, 1])                       # 2 cos(pi/8)
    s = c * c * c - c * 3                # 2 sin(pi/8)
    r2 = c * c - 2                       # sqrt 2
    need(r2 * r2 == El([2]) and c * c + s * s == El([4]) and c * s == r2, "field: sqrt2, cos and sin of pi/8")
    co, si = c * Fr(1, 2), s * Fr(1, 2)
    X0 = [[co, O, O], [O, si, O]]
    N0 = [[-si, O, O], [O, co, O]]

    def mm(a, b):
        return [[tsum((a[i][m] * b[m][j] for m in range(len(b))), O) for j in range(len(b[0]))] for i in range(len(a))]

    def act(g, X):
        a, b = mm(g[0], X), mm(X, g[1])
        return [[a[i][j] - b[i][j] for j in range(3)] for i in range(2)]
    ip = lambda a, b: tsum((a[i][j] * b[i][j] for i in range(2) for j in range(3)), O)
    z2 = [[O] * 2 for _ in range(2)]

    def so3(i, j):
        m = [[O] * 3 for _ in range(3)]
        m[i][j], m[j][i] = -I, I
        return m
    J = ([[O, -I], [I, O]], [[O] * 3 for _ in range(3)])
    L = {(i, j): (z2, so3(i, j)) for i, j in ((0, 1), (0, 2), (1, 2))}
    comb = lambda *t: ([[tsum((g[0][i][j] * k for k, g in t), O) for j in range(2)] for i in range(2)],
                       [[tsum((g[1][i][j] * k for k, g in t), O) for j in range(3)] for i in range(3)])
    # Lie algebra elements whose action on X0 gives the principal directions, normalised to length 1
    raw = [comb((I, J), (I, L[0, 1])), L[0, 2], comb((I, J), (-I, L[0, 1])), L[1, 2]]
    inv_len = []
    cand = [r2 * (co - si), co, r2 * (co + si), si]
    for g, ln in zip(raw, cand):
        v = act(g, X0)
        if not ip(v, v) == ln * ln:
            raise SystemExit("FAILED: length of a principal direction")
        inv_len.append(I / ln)
    g = [comb((k, r)) for k, r in zip(inv_len, raw)]
    ev = [act(a, X0) for a in g]
    need(all(ip(ev[i], ev[j]) == (I if i == j else O) for i in R4 for j in R4) and all(ip(v, X0) == O and ip(v, N0) == O for v in ev),
         "Cartan: orthonormal tangent frame")
    dN = [act(a, N0) for a in g]
    h = [[-ip(dN[i], ev[j]) for j in R4] for i in R4]
    lam = [h[i][i] for i in R4]
    need(all(h[i][j] == O for i in R4 for j in R4 if i != j) and lam == [I + r2, r2 - 1, I - r2, -I - r2],
         "Cartan: principal curvatures 1+sqrt2, sqrt2-1, 1-sqrt2, -1-sqrt2")
    # the fields E_a(kX0) = k.e_a:  nabla_{E_k} E_i = tangential part of g_k.e_i = sum_j G_ijk e_j
    G = {}
    for k in R4:
        for i in R4:
            w = act(g[k], ev[i])
            for j in R4:
                G[i, j, k] = ip(w, ev[j])
    hh = lambda i, j: lam[i] if i == j else O
    T = {(i, j, k): -tsum((G[i, a, k] * hh(a, j) + G[j, a, k] * hh(i, a) for a in R4), O) for i, j, k in it.product(R4, repeat=3)}
    H = {(i, j, k, m): -tsum((G[i, a, m] * T[a, j, k] + G[j, a, m] * T[i, a, k] + G[k, a, m] * T[i, j, a] for a in R4), O)
         for i, j, k, m in it.product(R4, repeat=4)}
    res, v = identities(lam, T, H, I, El)
    for n, ok in res.items():
        need(ok, "Cartan: " + n)
    tl = [T[tuple(i for i in R4 if i != l)] for l in R4]
    t2 = [a * a for a in tl]
    want = [O, El([8]) + r2 * 4, O, El([8]) - r2 * 4]
    need(t2 in (want, want[::-1]) and all(T[k] == O for k in T if len(set(k)) < 3), "Cartan: h_iik = 0 and {t_l^2} = (0, 8+4sqrt2, 0, 8-4sqrt2) up to reversing the order")
    print("     in the order lambda_1 > ... > lambda_4, the squares h_ijk^2 (l missing) are "
          + ", ".join("%s%+d sqrt2" % ((a.v[0] + 2 * a.v[2]), a.v[2]) for a in t2))
    need(v['N'] == El([96]) and v['H2'] == El([2112]) and v['A2B'] == El([672]) and v['AB2'] == El([544]) and v['sig'] == El([12]) and v['f3'] == O,
         "Cartan: S=12, f3=0, |grad h|^2=96, |grad^2 h|^2=2112, A-2B=672, 2A+B=544")
    K = lam[0] * lam[1] * lam[2] * lam[3]
    need(K == I and 6 - v['sig'] + K * 6 == O, "Cartan: K=1 and 6-S+6K=0")
    # the incorrect values from an earlier version of our notes
    bad = [El([4]) - r2 * 2, El([4]) + r2 * 2, El([4]) + r2 * 2, El([4]) - r2 * 2]
    root = [s, c, c, s]                  # s^2 = 2 - sqrt2, c^2 = 2 + sqrt2
    Tb = {k: O for k in T}
    for l in R4:
        a = root[l] * r2                 # (a)^2 = 2 (2 -+ sqrt2) = 4 -+ 2 sqrt2
        if not a * a == bad[l]:
            raise SystemExit("FAILED: square root")
        for p in it.permutations([i for i in R4 if i != l]):
            Tb[p] = a
    Gb = {(i, j, k): (Tb[i, j, k] / (lam[i] - lam[j]) if i != j else O) for i, j, k in it.product(R4, repeat=3)}
    Hb = {(i, j, k, m): -tsum((Gb[i, a, m] * Tb[a, j, k] + Gb[j, a, m] * Tb[i, a, k] + Gb[k, a, m] * Tb[i, j, a] for a in R4), O)
          for i, j, k, m in it.product(R4, repeat=4)}
    resb, vb = identities(lam, Tb, Hb, I, El)
    failed = [n for n, ok in resb.items() if not ok]
    print("     incorrect values (4-2sqrt2, 4+2sqrt2, 4+2sqrt2, 4-2sqrt2) fail: " + "; ".join(failed))
    need(failed == ['Ricci identities, all other index types', 'Simons: Lap h = (4 eps - |h|^2) h', 'B1'],
         "exactly these three identities fail for the incorrect values; they hold for the correct ones")
    return lam, T, H


def scaled_cartan():
    """The field used for the data scaled to |h| = 1 (it contains c and sqrt3)."""
    # 1/sqrt12 = sqrt3/6.  The scaled data are lam*r, T*r^2, H*r^3 with r = 1/sqrt12, r^2 = 1/12.
    # Q(2cos(pi/24)) contains c = 2cos(pi/8) and sqrt3 = 2cos(pi/6).  With t = 2cos(pi/24):
    # minimal polynomial t^8 - 8t^6 + 20t^4 - 16t^2 + 1.
    El = field([1, 0, -16, 0, 20, 0, -8, 0])
    t = El([0, 1])
    cheb = [El([2]), t]
    for _ in range(12):
        cheb.append(t * cheb[-1] - cheb[-2])          # cheb[k] = 2cos(k pi/24)
    c, sqrt3, sqrt2 = cheb[3], cheb[4], cheb[6]
    need(cheb[12] == El([0]) and sqrt3 * sqrt3 == El([3]) and sqrt2 * sqrt2 == El([2]) and c * c == sqrt2 + 2, "field Q(2cos(pi/24)): sqrt2, sqrt3 and 2cos(pi/8)")
    return El, c, sqrt3


if __name__ == '__main__':
    lam, T, H = cartan()
    El, c, sqrt3 = scaled_cartan()
    cp = [El([1]), c, c * c, c * c * c]
    emb = lambda a: tsum((cp[k] * a.v[k] for k in R4), El([0]))
    r = sqrt3 * Fr(1, 6)
    lams = [emb(a) * r for a in lam]
    Ts = {k: emb(a) * Fr(1, 12) for k, a in T.items()}
    Hs = {k: emb(a) * r * Fr(1, 12) for k, a in H.items()}
    res, v = identities(lams, Ts, Hs, El([Fr(1, 12)]), El)
    need(all(res.values()) and v['sig'] == El([1]), "Cartan scaled to |h|=1, eps=1/12: all identities hold")
    for sgn in (1, -1):
        theta_check("Cartan", lams, Ts, Hs, El([Fr(1, 12)]), El, sgn)
    O = El([0])
    T0 = {k: O for k in it.product(R4, repeat=3)}
    H0 = {k: O for k in it.product(R4, repeat=4)}
    hf = El([Fr(1, 2)])
    for name, l0 in (("Clifford S^2 x S^2", [hf, hf, -hf, -hf]), ("Clifford S^1 x S^3", [sqrt3 * Fr(1, 6)] * 3 + [sqrt3 * Fr(-1, 2)])):
        res, v = identities(l0, T0, H0, El([Fr(1, 4)]), El)
        need(all(res.values()) and v['sig'] == El([1]), name + ", eps=1/4: all identities hold")
        for sgn in (1, -1):
            theta_check(name, l0, T0, H0, El([Fr(1, 4)]), El, sgn)
    # no certificate may be accepted on an interval that contains S=4 or S=12
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificates.json')
    for lo, hi in ((Fr(39, 10), Fr(41, 10)), (Fr(119, 10), Fr(121, 10))):
        for ci, b in enumerate(CB.load(path), 1):
            if all(CB.prove_pos(p, 1 / hi, 1 / lo, maxbox=200)[0] is True for p in CB.conditions(b).values()):
                raise SystemExit("FAILED: certificate %d accepted on [%s, %s]" % (ci, lo, hi))
        need(True, "no certificate is accepted on S in [%s, %s]" % (lo, hi))
    print("ALL EXAMPLE CHECKS PASSED")
