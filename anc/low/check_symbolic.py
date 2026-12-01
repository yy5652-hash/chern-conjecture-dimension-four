"""Exact symbolic check of the formulas of Sections 2 and 5-7 (polynomial identities over Q; no sampling, no floats).

Part 1.  Commutator tensor, Simons, B1 and the commutator part of B2, from the Gauss and Ricci formulas in full
         index notation, with every first-order constraint solved.
Part 2.  For each of the 18 multipliers, with a generic multiplier phi(f3,K): Theta, computed from the jets with
         the matrix product rule, equals the formula of Section 6 of the paper.  This is an identity in all
         the variables (principal curvatures, eps, the 20 components h_ijk, the 35 components U_ijkl).
Part 3.  The same formulas equal what checker 1 builds from a generic multiplier.
Part 4.  All 14 polynomials of every certificate agree for checker 1, checker 2 and the formulas of the paper.
Part 5.  With the constant form of B1 (see the remark on the two forms of B1 in Section 6), every certificate violates some condition at
         an explicit rational point.
"""
import itertools as it
import os
import sys

if not __debug__:
    sys.exit("refusing to run with python -O")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from flint import Ordering, fmpq, fmpq_mpoly_ctx

import check_box as CB
import check_triangle as CT
from paper_formulas import formulas

R4 = range(4)


def need(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)
    print("ok   " + msg, flush=True)


def make(names):
    ctx = fmpq_mpoly_ctx.get(tuple(names), Ordering.lex)
    g = dict(zip(names, ctx.gens()))
    return g, ctx.constant(fmpq(0)), ctx.constant(fmpq(1))


def tsum(items, zero):
    s = zero
    for t in items:
        s = s + t
    return s


# ---------------------------------------------------------------- Part 1
def part1():
    names = ['x', 'y', 'z', 'e'] + ['T%d' % i for i in R4] + ['al%d' % k for k in R4] + ['be%d' % k for k in R4]
    g, O, I = make(names)
    x, y, z, e = (g[n] for n in 'xyze')
    hf = fmpq(1, 2)
    lam = [(x + y + z) * hf, (x - y - z) * hf, (-x + y - z) * hf, (-x - y + z) * hf]
    sig = tsum((a * a for a in lam), O)
    f3 = tsum((a * a * a for a in lam), O)
    need(sig == x * x + y * y + z * z and tsum(lam, O) == O, "coordinates: trace 0, |lambda|^2 = x^2+y^2+z^2")
    dl = lambda i, j: I if i == j else O
    h = [[lam[i] if i == j else O for j in R4] for i in R4]
    # grad h: free h_ijk for distinct i,j,k; for each k, (h_11k,...,h_44k) spans {1,lambda}^perp (lambda_1 != lambda_2)
    T = {}
    for m in R4:
        for p in it.permutations([i for i in R4 if i != m]):
            T[p] = g['T%d' % m]
    for k in R4:
        a, b = g['al%d' % k], g['be%d' % k]
        v = [a * (lam[1] - lam[2]) + b * (lam[1] - lam[3]), a * (lam[2] - lam[0]) + b * (lam[3] - lam[0]), a * (lam[0] - lam[1]), b * (lam[0] - lam[1])]
        need(tsum(v, O) == O and tsum((lam[i] * v[i] for i in R4), O) == O, "first-order constraints for k=%d" % (k + 1))
        for i in R4:
            for p in set(it.permutations((i, i, k))):
                T[p] = v[i]
    Rm = {}
    for i, j, k, l in it.product(R4, repeat=4):
        Rm[i, j, k, l] = e * (dl(i, k) * dl(j, l) - dl(i, l) * dl(j, k)) + h[i][k] * h[j][l] - h[i][l] * h[j][k]
    dR = {}
    for i, j, k, l, m in it.product(R4, repeat=5):
        dR[i, j, k, l, m] = T[i, k, m] * h[j][l] + h[i][k] * T[j, l, m] - T[i, l, m] * h[j][k] - h[i][l] * T[j, k, m]
    P = {}
    for i, j, k, l in it.product(R4, repeat=4):
        P[i, j, k, l] = h[i][i] * Rm[i, j, k, l] + h[j][j] * Rm[j, i, k, l]
    kap = lambda i, j: (lam[i] - lam[j]) * (e + lam[i] * lam[j])
    need(all(P[i, j, k, l] == (kap(i, j) if (k, l) == (i, j) else O - kap(i, j) if (k, l) == (j, i) else O) if i != j else P[i, j, k, l] == O
             for i, j, k, l in it.product(R4, repeat=4)), "P_ijkl: only P_ijij = -P_ijji = kappa_ij, i != j")

    def dP(i, j, k, l, m):
        s = h[i][i] * dR[i, j, k, l, m] + h[j][j] * dR[j, i, k, l, m]
        for a in R4:
            s = s + T[i, a, m] * Rm[a, j, k, l] + T[a, j, m] * Rm[a, i, k, l]
        return s
    # Simons: h_ijkk = (trace part = 0) + sum_k P_ikjk, see the proof of Lemma 2.1
    need(all(tsum((P[i, k, j, k] for k in R4), O) == (e * 4 - sig) * h[i][j] for i in R4 for j in R4), "Simons: sum_k P_ikjk = (4 eps - |h|^2) h_ij")
    N = tsum((t * t for t in T.values()), O)
    A = tsum((lam[i] * lam[i] * t * t for (i, j, k), t in T.items()), O)
    B = tsum((lam[i] * lam[j] * t * t for (i, j, k), t in T.items()), O)
    E1 = tsum((lam[i] * t * t for (i, j, k), t in T.items()), O)
    E3 = tsum((lam[i]**3 * t * t for (i, j, k), t in T.items()), O)
    E21 = tsum((lam[i]**2 * lam[j] * t * t for (i, j, k), t in T.items()), O)

    def curv(i, j, k, a, l):
        """h_ijka;l - h_ijka;(l before a): the commutator of the last two derivatives k,l of h_ija, as in (2.3)"""
        return tsum((T[m, j, a] * Rm[m, i, k, l] + T[i, m, a] * Rm[m, j, k, l] + T[i, j, m] * Rm[m, a, k, l] for m in R4), O)
    s = (e * 4 - sig) * N
    for (i, j, k), t in T.items():
        for l in R4:
            s = s + t * (dP(i, j, k, l, l) + curv(i, j, k, l, l))
    need(O - s == (sig - e * 11) * N + (A - B * 2) * 3, "B1: -<grad h, Lap grad h> = (|h|^2 - 11 eps)|grad h|^2 + 3(A-2B)")
    # B2: the part without second derivatives of h
    Cij = {}
    for i, j in it.product(R4, repeat=2):
        Cij[i, j] = tsum((lam[a] * P[i, a, j, a] for a in R4), O)
        hh = h[i][j]
        want = (sig * hh * hh - e * sig - f3 * hh) if i == j else O
        if Cij[i, j] != want:
            raise SystemExit("FAILED: C_ij")
    need(True, "C_ij = sum h_ab P_iajb = |h|^2 (h^2)_ij - eps |h|^2 delta_ij - f3 h_ij")
    s = O
    for (i, j, k), t in T.items():
        for a in R4:
            s = s + t * lam[a] * (dP(i, a, j, a, k))
            for b in R4:
                s = s + t * T[a, b, k] * P[i, a, j, b]
            s = s + t * lam[a] * (dP(i, j, k, a, a) + curv(i, j, k, a, a))
    need(s == (sig + e) * E1 * 3 - f3 * N + E21 * 6 - E3 * 3, "B2: the terms without grad^2 h are 3(|h|^2+eps)E1 - f3|grad h|^2 + 6 E21 - 3 E3")
    need(sig * E1 * 3 + f3 * N - E21 * 6 - E3 * 6 == O, "3|h|^2 E1 + f3|grad h|^2 = 6 E21 + 6 E3; so these terms are also (6|h|^2+3 eps)E1 - 9 E3")
    G = tsum((kap(i, k) * kap(i, k) for i in R4 for k in R4), O)
    lhs = tsum((lam[i] * lam[k] * (lam[i] - lam[k]) * kap(i, k) for i in R4 for k in R4), O)
    need(lhs == G - e * (e * 8 * sig - sig * sig * 2), "sum lambda_i lambda_k (lambda_i-lambda_k) kappa_ik = G - eps (8 eps |h|^2 - 2|h|^4)")


# ---------------------------------------------------------------- Part 2
def part2():
    t3 = list(it.combinations_with_replacement(R4, 3))
    t4 = list(it.combinations_with_replacement(R4, 4))
    nm = lambda p, t: p + ''.join(map(str, t))
    names = ['l0', 'l1', 'l2', 'l3', 'e', 'phi', 'pf', 'pk'] + [nm('T', t) for t in t3] + [nm('U', t) for t in t4]
    g, O, I = make(names)
    lam = [g['l%d' % i] for i in R4]
    e = g['e']
    T = {p: g[nm('T', t)] for t in t3 for p in it.permutations(t)}
    U = {p: g[nm('U', t)] for t in t4 for p in it.permutations(t)}
    kap = lambda i, j: (lam[i] - lam[j]) * (e + lam[i] * lam[j])

    def P(i, j, k, l):
        if i == j:
            return O
        return kap(i, j) if (k, l) == (i, j) else O - kap(i, j) if (k, l) == (j, i) else O
    q = fmpq(1, 4)
    W = {(i, j, k, l): (P(i, j, k, l) + P(i, k, j, l) + P(j, k, i, l)) * q for i, j, k, l in it.product(R4, repeat=4)}
    H = {k: U[k] + W[k] for k in W}
    need(all(H[i, j, k, l] - H[i, j, l, k] == P(i, j, k, l) for i, j, k, l in it.product(R4, repeat=4)), "U + W satisfies every Ricci identity")
    need(all(H[i, j, k, l] == H[p[0], p[1], p[2], l] for i, j, k, l in it.product(R4, repeat=4) for p in it.permutations((i, j, k))), "U + W is symmetric in the first three indices")
    need(tsum((U[k] * W[k] for k in W), O) == O, "<U,W> = 0")
    need(tsum((W[k] * W[k] for k in W), O) == tsum((kap(i, k) * kap(i, k) for i in R4 for k in R4), O) * fmpq(3, 4), "|W|^2 = (3/4) sum kappa_ik^2")
    need(all(H[i, i, k, k] == U[i, i, k, k] + kap(i, k) * fmpq(1, 2) for i in R4 for k in R4), "h_iikk = U_iikk + kappa_ik/2")

    # matrix jets (value, first derivatives [k], second derivatives [k][l]); the last index is the last derivative
    def mm(a, b):
        return [[tsum((a[i][m] * b[m][j] for m in R4 if a[i][m] != O and b[m][j] != O), O) for j in R4] for i in R4]

    def madd(*ms):
        return [[tsum((m[i][j] for m in ms), O) for j in R4] for i in R4]

    def jmul(a, b):
        return (mm(a[0], b[0]),
                [madd(mm(a[1][k], b[0]), mm(a[0], b[1][k])) for k in R4],
                [[madd(mm(a[2][k][l], b[0]), mm(a[1][k], b[1][l]), mm(a[1][l], b[1][k]), mm(a[0], b[2][k][l])) for l in R4] for k in R4])
    zm = [[O] * 4 for _ in R4]
    A0 = [[lam[i] if i == j else O for j in R4] for i in R4]
    A = (A0, [[[T[i, j, k] for j in R4] for i in R4] for k in R4],
         [[[[H[i, j, k, l] for j in R4] for i in R4] for l in R4] for k in R4])
    pows = [([[I if i == j else O for j in R4] for i in R4], [zm] * 4, [[zm] * 4] * 4), A]
    pows.append(jmul(A, A))
    pows.append(jmul(pows[2], A))
    p4 = jmul(pows[2], pows[2])
    tr = lambda m: tsum((m[i][i] for i in R4), O)
    jt = lambda p, c: ([tr(p[1][k]) * c for k in R4], [[tr(p[2][k][l]) * c for l in R4] for k in R4])
    F = jt(pows[3], fmpq(1))             # f3 = tr A^3
    K = jt(p4, fmpq(-1, 4))              # K = 1/8 - tr(A^4)/4 on M, because tr A = 0 and |A|^2 = 1 on M
    phi, pf, pk = g['phi'], g['pf'], g['pk']
    dphi = [pf * F[0][k] + pk * K[0][k] for k in R4]
    N = tsum((t * t for t in T.values()), O)
    Aq = tsum((lam[i]**2 * t * t for (i, j, k), t in T.items()), O)
    Bq = tsum((lam[i] * lam[j] * t * t for (i, j, k), t in T.items()), O)
    H2 = tsum((v * v for v in H.values()), O)
    Qkl = [[tsum((T[i, j, k] * T[i, j, l] for i in R4 for j in R4), O) for l in R4] for k in R4]
    for name, p in [(n, p) for n in ('a', 'b', 'rho', 'tau') for p in R4] + [('omega', 0), ('nu', 0)]:
        Ap, dAp = pows[p][0], pows[p][1]
        if name in ('a', 'b'):
            V, dV = F if name == 'a' else K
            Th = O
            for k in R4:
                for j in R4:
                    Th = Th + dphi[k] * Ap[k][j] * V[j] + phi * dAp[k][k][j] * V[j] + phi * Ap[k][j] * dV[j][k]
        elif name == 'rho':
            Th = phi * tsum((Ap[k][l] * (tsum((A0[i][j] * H[i, j, k, l] for i in R4 for j in R4), O) + Qkl[k][l]) for k in R4 for l in R4), O)
        elif name == 'tau':
            Th = phi * tsum((Ap[k][l] * H[i, i, k, l] for k in R4 for l in R4 for i in R4), O)
        elif name == 'omega':
            Th = phi * (N - (I - e * 4))
        else:
            Th = O - phi * (H2 - (I - e * 11) * N - (Aq - Bq * 2) * 3)
        val = {n: [O] * 4 for n in ('a', 'b', 'rho', 'tau')}
        df = {n: [O] * 4 for n in ('a', 'b')}
        dK = {n: [O] * 4 for n in ('a', 'b')}
        val['omega'] = val['nu'] = O
        if name in ('omega', 'nu'):
            val[name] = phi
        else:
            val[name][p] = phi
        if name in ('a', 'b'):
            df[name][p] = pf
            dK[name][p] = pk
        c, s, w, t, M, kp, u_, v_ = formulas(lam, e, val, df, dK, O, I, fmpq)
        rhs = c - val['nu'] * tsum((v * v for v in U.values()), O)
        for i in R4:
            for k in R4:
                rhs = rhs + (s[i][k] + s[k][i]) * U[i, i, k, k] * fmpq(1, 2)
        for l in R4:
            idx = tuple(i for i in R4 if i != l)
            rhs = rhs + t[l] * T[idx]**2
        for d in R4:
            for i in R4:
                for j in R4:
                    rhs = rhs + T[i, i, d] * M[d][i][j] * T[j, j, d]
        need(Th == rhs, "Theta formula, multiplier %s_%d (identity in all variables)" % (name, p))


# ---------------------------------------------------------------- Parts 3, 4 and 5
def part3():
    g, O, I = make(['x', 'y', 'z', 'e', 'phi', 'pf', 'pk'])
    x, y, z, e, phi, pf, pk = (g[n] for n in ('x', 'y', 'z', 'e', 'phi', 'pf', 'pk'))
    hf = fmpq(1, 2)
    lam = [(x + y + z) * hf, (x - y - z) * hf, (-x + y - z) * hf, (-x - y + z) * hf]

    def conv(p):
        r = O
        for m, c in p.terms():
            t = I * fmpq(int(c.numerator), int(c.denominator))
            for b, k in zip((x, y, z, e), m):
                if k:
                    t = t * b**int(k)
            r = r + t
        return r
    u = [a * a * 3 for a in lam]
    v = [O - a * a * a for a in lam]
    for name, p in CT.NAMES:
        val = {n: [O] * 4 for n in ('a', 'b', 'rho', 'tau')}
        df = {n: [O] * 4 for n in ('a', 'b')}
        dK = {n: [O] * 4 for n in ('a', 'b')}
        val['omega'] = val['nu'] = O
        if name in ('omega', 'nu'):
            val[name] = phi
        else:
            val[name][p] = phi
        if name in ('a', 'b'):
            df[name][p] = pf
            dK[name][p] = pk
        c, s, w, t, M, kp, u_, v_ = formulas(lam, e, val, df, dK, O, I, fmpq)
        c0, S0, t0, dg0, g0 = CT.BASE[name, p]
        ok = c == phi * conv(c0)
        ok = ok and all((s[i][k] + s[k][i]) * hf == phi * conv(S0[i][k]) for i in R4 for k in R4)
        ok = ok and all(t[i] == phi * conv(t0[i]) for i in R4)
        for d in R4:
            gd = [conv(q) for q in g0[d]]
            for i in R4:
                for j in R4:
                    m = phi * conv(dg0[d][i][j])
                    if name in ('a', 'b'):
                        m = m + ((pf * u[i] + pk * v[i]) * gd[j] + gd[i] * (pf * u[j] + pk * v[j])) * hf
                    ok = ok and m == M[d][i][j]
        need(ok, "paper = checker 1 for a generic multiplier %s_%d (c, symmetrised s, t_l, M_d)" % (name, p))


def part4():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'certificates.json')
    c1, c2 = CT.load(path), CB.load(path)
    need(len(c1) == len(c2), "both checkers read %d certificates" % len(c1))
    X, Y, Z, E, I, O = CB.X, CB.Y, CB.Z, CB.E, CB.ONE, CB.ZERO
    ctx = CB.ctx
    r2 = X**2 + Y**2 + Z**2
    hf = fmpq(1, 2)
    lam = [(X + Y + Z) * hf, (X - Y - Z) * hf, (Y - X - Z) * hf, (Z - X - Y) * hf]
    f3 = tsum((a**3 for a in lam), O)
    K = lam[0] * lam[1] * lam[2] * lam[3]

    def hom(p, D=None):
        deg = {}
        for m, c in p.to_dict().items():
            deg.setdefault(sum(int(t) for t in m[:3]), {})[m] = c
        top = max(deg)
        if any((top - t) % 2 for t in deg):
            raise SystemExit("FAILED: parity")
        if D is None:
            D = top
        return tsum((ctx.from_dict(v) * r2**((D - t) // 2) for t, v in deg.items()), O), D

    def conv(p):
        return ctx.from_dict({tuple(int(t) for t in m): fmpq(int(c.numerator), int(c.denominator)) for m, c in p.terms()})
    B3 = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    def paper(b, constant_form=False):
        ev = lambda d: tsum((f3**i * K**j * CB.q(v) for (i, j), v in d.items()), O)
        d1 = lambda d: tsum((f3**(i - 1) * K**j * CB.q(v * i) for (i, j), v in d.items() if i), O)
        d2 = lambda d: tsum((f3**i * K**(j - 1) * CB.q(v * j) for (i, j), v in d.items() if j), O)
        val = {n: [ev(t) for t in b[n]] for n in ('a', 'b', 'rho', 'tau')}
        val['omega'], val['nu'] = ev(b['omega']), ev(b['nu'])
        if constant_form:            # |grad h|^2 replaced by 1-4 eps in B1, see the remark on the two forms of B1 in the paper
            val['omega'] = val['omega'] - val['nu'] * (I - E * 11)
        df = {n: [d1(t) for t in b[n]] for n in ('a', 'b')}
        dK = {n: [d2(t) for t in b[n]] for n in ('a', 'b')}
        c, s, w, t, M, kp, u_, v_ = formulas(lam, E, val, df, dK, O, I, fmpq)
        sh = [[(s[i][k] + s[k][i]) * hf for k in R4] for i in R4]
        mine = {'-nu': O - val['nu']}
        mine['cone'] = val['nu'] * c * 4 + tsum((sh[i][k]**2 * (fmpq(1) if i == k else fmpq(1, 3)) for i in R4 for k in R4), O)
        for l in R4:
            mine['t%d' % (l + 1)] = t[l]
        V = [X, Y, Z]
        for d in R4:
            N = [[tsum((M[d][i][j] * (B3[i][p] * B3[j][q_]) for i in R4 for j in R4), O) * fmpq(1, 4) for q_ in range(3)] for p in range(3)]
            rNr = tsum((V[p] * V[q_] * N[p][q_] for p in range(3) for q_ in range(3)), O)
            mine['trace%d' % (d + 1)] = r2 * (N[0][0] + N[1][1] + N[2][2]) - rNr
            # r^T adj(N) r = - det of the matrix N bordered by r
            m4 = [N[0] + [X], N[1] + [Y], N[2] + [Z], [X, Y, Z, O]]
            det = O
            for perm in it.permutations(range(4)):
                sg = (-1)**sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
                det = det + m4[0][perm[0]] * m4[1][perm[1]] * m4[2][perm[2]] * m4[3][perm[3]] * sg
            mine['-det%d' % (d + 1)] = det
        return mine

    total = 0
    for a, b in zip(c1, c2):
        mine = paper(b)
        second = {}
        for n, p in CB.conditions(b).items():
            key = ('-nu' if n == 'nu' else 'cone' if n == 'cone' else 't%d' % (int(n[1:]) + 1) if n[0] == 't' and n[1] != 'r'
                   else 'trace%d' % (int(n[2:]) + 1) if n.startswith('tr') else '-det%d' % (int(n[3:]) + 1))
            second[key] = O - p
        first = {n: (conv(p), D) for n, p, D in CT.conditions(a)}
        if not (set(first) == set(second) == set(mine) and len(mine) == 14):
            raise SystemExit("FAILED: names of the conditions")
        for n, (p, D) in first.items():
            if not (hom(second[n], D)[0] == p and hom(mine[n], D)[0] == p):
                raise SystemExit("FAILED: certificate %d, condition %s differs" % (a['id'], n))
            total += 1
        need(True, "certificate %d: all 14 polynomials agree (checker 1, checker 2, paper)" % a['id'])
    need(total == 14 * len(c1), "%d polynomials compared" % total)
    # Part 5: the other form of B1 (|grad h|^2 replaced by its constant value) does not work with these certificates
    n = 12
    pts = [(fmpq(1), fmpq(i, n), fmpq(j, n)) for i in range(n + 1) for j in range(i + 1)]
    for b, a in zip(c2, c1):
        bad = []
        eps = [CB.q(1 / v) for v in b['S']]
        for name, p in paper(b, True).items():
            h, _ = hom(p)
            if any(h(t[0], t[1], t[2], e0) >= 0 for t in pts for e0 in eps):
                bad.append(name)
        need(bad, "certificate %d with the constant form of B1: violated at an explicit point: %s" % (a['id'], " ".join(bad)))


if __name__ == '__main__':
    part1()
    part2()
    part3()
    part4()
    print("ALL SYMBOLIC CHECKS PASSED")
