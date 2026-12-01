"""Exact symbolic check of the identities in the proof of Theorem 1 (no point with principal curvatures a,a,a,-3a).

Variables: the 12 free components of grad h (5 for b, 7 for c) and the 16 free components of grad^2 h
(7 for D, 9 for H).  All identities are polynomial identities over Q; no sampling, no floats.
Scaling: lambda = (1,1,1,-3), |h|^2 = 12, eps = 3 - N/48 with N = |grad h|^2.
"""
import itertools as it
import sys

if not __debug__:
    sys.exit("refusing to run with python -O")

from flint import Ordering, fmpq, fmpq_mpoly_ctx

R3, R4 = range(3), range(4)
q = fmpq


def need(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)
    print("ok   " + msg, flush=True)


bn = ['b11', 'b12', 'b13', 'b22', 'b23']
cn = ['c111', 'c112', 'c113', 'c122', 'c222', 'c223', 'c123']
dn = ['D%d%d%d' % t for t in it.combinations_with_replacement((1, 2, 3), 3) if t.count(3) < 2]
hn = ['H%d%d%d%d' % t for t in it.combinations_with_replacement((1, 2, 3), 4) if t.count(3) < 2]
names = bn + cn + dn + hn
ctx = fmpq_mpoly_ctx.get(tuple(names), Ordering.lex)
g = dict(zip(names, ctx.gens()))
O, I = ctx.constant(q(0)), ctx.constant(q(1))


def S(items):
    s = O
    for t in items:
        s = s + t
    return s


need(len(bn) + len(cn) == 12 and len(dn) == 7 and len(hn) == 9, "12 + 7 + 9 variables")
b = [[g['b11'], g['b12'], g['b13']], [g['b12'], g['b22'], g['b23']], [g['b13'], g['b23'], O - g['b11'] - g['b22']]]
c = {}


def fill(d, t, v):
    for p in it.permutations(t):
        d[p] = v


for n in cn:
    fill(c, tuple(int(ch) - 1 for ch in n[1:]), g[n])
fill(c, (0, 2, 2), O - g['c111'] - g['c122'])
fill(c, (1, 2, 2), O - g['c112'] - g['c222'])
fill(c, (2, 2, 2), O - g['c113'] - g['c223'])
need(all(S(c[i, i, k] for i in R3) == O for k in R3) and S(b[i][i] for i in R3) == O, "b and c are trace-free")
lam = [1, 1, 1, -3]
T = {}
for i, j, k in it.product(R4, repeat=3):
    r = [m for m in (i, j, k) if m < 3]
    T[i, j, k] = c[i, j, k] if len(r) == 3 else b[r[0]][r[1]] if len(r) == 2 else O
Cc, be = S(v * v for v in c.values()), S(b[i][j]**2 for i in R3 for j in R3)
N = S(v * v for v in T.values())
need(N == Cc + be * 3, "N = |c|^2 + 3|b|^2")
eps = I * 3 - N * q(1, 48)
Q = [[S(T[i, j, k] * T[i, j, l] for i in R4 for j in R4) for l in R4] for k in R4]
b2 = [[S(b[i][k] * b[k][j] for k in R3) for j in R3] for i in R3]
Qc = [[S(c[i, k, l] * c[j, k, l] for k in R3 for l in R3) for j in R3] for i in R3]
v = [S(c[k, i, j] * b[i][j] for i in R3 for j in R3) for k in R3]
need(all(Q[i][j] == Qc[i][j] + b2[i][j] * 2 for i in R3 for j in R3) and all(Q[3][k] == v[k] for k in R3) and Q[3][3] == be,
     "Q_ij = (Q_c + 2b^2)_ij, Q_4k = v_k, Q_44 = |b|^2")
Y = [[Q[i][j] * q(1, 4) for j in R3] for i in R3]
X = [[Y[i][j] - (N * q(1, 12) if i == j else O) for j in R3] for i in R3]
D, H = {}, {}
for n in dn:
    fill(D, tuple(int(ch) - 1 for ch in n[1:]), g[n])
for i in R3:                                    # trace of D = -v/4
    if i < 2:
        fill(D, (i, 2, 2), O - v[i] * q(1, 4) - D[0, 0, i] - D[1, 1, i])
fill(D, (2, 2, 2), O - v[2] * q(1, 4) - D[0, 0, 2] - D[1, 1, 2])
for n in hn:
    fill(H, tuple(int(ch) - 1 for ch in n[1:]), g[n])
for i, j in ((0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)):     # trace of H = -Y
    fill(H, (i, j, 2, 2), O - Y[i][j] - H[(0, 0, i, j)] - H[(1, 1, i, j)])
need(all(S(D[i, i, k] for i in R3) == O - v[k] * q(1, 4) for k in R3)
     and all(S(H[i, i, k, l] for i in R3) == O - Y[k][l] for k in R3 for l in R3), "tr D = -v/4, tr H = -Y")
# grad^2 h
W = {}
for i, j, k, l in it.product(R4, repeat=4):
    r = [m for m in (i, j, k) if m < 3]
    if len(r) == 3:
        W[i, j, k, l] = H[i, j, k, l] if l < 3 else D[i, j, k]
    elif len(r) == 2:
        W[i, j, k, l] = D[r[0], r[1], l] if l < 3 else X[r[0]][r[1]]
    elif len(r) == 1:
        W[i, j, k, l] = Q[r[0]][l] * q(1, 4)
    else:
        W[i, j, k, l] = Q[3][l] * q(1, 4)
dl = lambda i, j: 1 if i == j else 0


def Rm(i, j, k, l):
    n = dl(i, k) * dl(j, l) - dl(i, l) * dl(j, k)
    return (eps + I * (lam[i] * lam[j])) * n


need(all(W[i, j, k, l] - W[i, j, l, k] == Rm(i, j, k, l) * (lam[i] - lam[j]) for i, j, k, l in it.product(R4, repeat=4)), "all Ricci identities hold")
need(all(W[i, j, k, l] == W[p + (l,)] for i, j, k, l in it.product(R4, repeat=4) for p in it.permutations((i, j, k))), "symmetry in the first three indices")
need(all(S(W[i, i, k, l] for i in R4) == O and S(W[i, i, k, l] * lam[i] for i in R4) == O - Q[k][l] for k in R4 for l in R4), "trace identities for grad^2 h")
m = q(3, 2)
sq = S(w * w for w in W.values())
sqw = S(w * w * lam[k[3]] for k, w in W.items())
w3 = lambda f: S(t * t * f(lam[i], lam[j]) for (i, j, k), t in T.items())
A, B, E1, E21, E3 = w3(lambda x, y: x * x), w3(lambda x, y: x * y), w3(lambda x, y: x), w3(lambda x, y: x * x * y), w3(lambda x, y: x**3)
need(A - B * 2 == be * 21 - Cc and E1 == Cc - be and E21 == Cc + be * 7 and E3 == Cc - be * 25, "A-2B, E1, E21, E3 in terms of |c|^2, |b|^2")
Xi = S(T[i, j, k] * T[a, e_, k] * W[a, e_, i, j] for i, j, k, a, e_ in it.product(R4, repeat=5))
M = {(i, j, k, l): S(c[i, j, s] * c[k, l, s] for s in R3) + b[i][j] * b[k][l] for i, j, k, l in it.product(R3, repeat=4)}
Ga = {(i, j, k): S(c[i, j, s] * b[k][s] + c[j, k, s] * b[i][s] + c[i, k, s] * b[j][s] for s in R3) * q(1, 3) for i, j, k in it.product(R3, repeat=3)}
need(Xi == S(M[k] * H[k] for k in M) + S(Ga[k] * D[k] for k in Ga) * 4 + S(b2[i][j] * (X[i][j] + Y[i][j]) for i in R3 for j in R3) * 2,
     "Xi = <M,H> + 4<Gamma,D> + 2<b^2,X+Y>")
f3 = -24
B1 = sq - (I * 12 - eps * 11) * N - (A - B * 2) * 3
B2 = sqw - Xi * 3 + (I * 12 + eps) * E1 * 3 - N * f3 + E21 * 6 - E3 * 3
F = B1 + B2 * m
low = (eps * 11 - I * 9) * Cc + (eps * 33 - I * 99) * be + ((eps * 3 + I * 63) * Cc + (I * 153 - eps * 3) * be) * m
need(F == sq + sqw * m - Xi * 3 * m + low, "F: the terms without grad^2 h")
# invariants of (b,c)
QQ = S(Qc[i][j]**2 for i in R3 for j in R3)
Qb = S(Qc[i][j] * b2[i][j] for i in R3 for j in R3)
g2 = S(t * t for t in Ga.values())
vv = S(t * t for t in v)
Rr = S(c[i, j, e_] * c[k, l, e_] * S(c[i, k, s] * c[j, l, s] for s in R3) for i, j, k, l, e_ in it.product(R3, repeat=5))
J = S(S(c[i, j, s] * b[j][l] for j in R3) * S(c[l, k, s] * b[k][i] for k in R3) for s in R3 for i in R3 for l in R3)
need(Rr == Cc * Cc * q(1, 2) - QQ, "sum_{s,t} tr(c^s c^t c^s c^t) = |c|^4/2 - |Q_c|^2")
need(g2 == (Qb + J * 2) * q(1, 3), "|Gamma|^2 = (<Q_c,b^2> + 2J)/3")
need(S(b2[i][j]**2 for i in R3 for j in R3) == be * be * q(1, 2), "|b^2|^2 = |b|^4/2")
Pi = {(i, j, k, l): (M[i, j, k, l] + M[i, k, j, l] + M[i, l, j, k]) * q(1, 3) for i, j, k, l in M}
need(S(t * t for t in Pi.values()) == (Cc * Cc - QQ + vv * 2 + be * be * 2 + J * 4) * q(1, 3), "|Pi|^2")
need(all(S(Pi[i, i, k, l] for i in R3) == (Qc[k][l] + b2[k][l]) * q(2, 3) for k in R3 for l in R3)
     and all(S(Ga[i, i, k] for i in R3) == v[k] * q(2, 3) for k in R3), "traces of Pi and Gamma")
Hs = {k: H[k] - Pi[k] * q(9, 10) for k in H}
Ds = {k: D[k] - Ga[k] * q(9, 4) for k in D}


def tf4(t):
    z = [[S(t[i, i, k, l] for i in R3) for l in R3] for k in R3]
    tz = S(z[i][i] for i in R3)
    om = [[(z[i][j] - (tz * q(1, 10) if i == j else O)) * q(1, 7) for j in R3] for i in R3]
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    out = {}
    for k in t:
        s = t[k]
        for a, e_ in pairs:
            if k[a] == k[e_]:
                r = [k[x_] for x_ in range(4) if x_ not in (a, e_)]
                s = s - om[r[0]][r[1]]
        out[k] = s
    return out, S(z[i][j]**2 for i in R3 for j in R3) * q(6, 7) - tz * tz * q(3, 35)


def tf3(t):
    z = [S(t[i, i, k] for i in R3) for k in R3]
    out = {}
    for k in t:
        s = t[k]
        for a, e_, r in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            if k[a] == k[e_]:
                s = s - z[k[r]] * q(1, 5)
        out[k] = s
    return out, S(t_ * t_ for t_ in z) * q(3, 5)


H0, h_tr = tf4(Hs)
D0, d_tr = tf3(Ds)
need(all(S(H0[i, i, k, l] for i in R3) == O for k in R3 for l in R3) and all(S(D0[i, i, k] for i in R3) == O for k in R3), "H0 and D0 are trace-free")
nH, nD = S(t * t for t in H0.values()), S(t * t for t in D0.values())
need(S(t * t for t in Hs.values()) == nH + h_tr and S(t * t for t in Ds.values()) == nD + d_tr, "orthogonal decomposition into trace-free and trace parts")
G = (Cc * Cc * q(-97, 5600) + QQ * q(57, 28) + be * Cc * q(10953, 2800) + be * be * q(1223, 5600) + vv * q(11, 2) + Qb * q(3, 28) - g2 * q(243, 10))
extra = eps * (Cc * q(31, 2) + be * q(57, 2)) + (I - N * q(1, 144)) * (Cc * q(171, 2) + be * q(261, 2))
need(F == nH * q(5, 2) + nD * 4 + extra + G, "F = (5/2)|H0|^2 + 4|D0|^2 + extra + G (identity in all 28 variables)")
need({sum(int(t) for t in k) for k in G.to_dict()} == {4}, "G is a quartic form (%d monomials)" % len(G.to_dict()))
need(q(-97, 5600) + q(57, 28) * q(1, 3) == q(529, 800) and q(9, 25) < q(4) * q(529, 800) * q(1223, 5600), "529/800 and 9/25 < 4(529/800)(1223/5600)")
# Phi for diagonal b = diag(-2s, s+d, s-d): blocks
ctx2 = fmpq_mpoly_ctx.get(('s', 'd', 'u1', 'w1', 'u2', 'w2', 'u3', 'w3', 't'), Ordering.lex)
s, d, u1, w1, u2, w2, u3, w3_, t = ctx2.gens()
O2 = ctx2.constant(q(0))


def S2(items):
    r = O2
    for a in items:
        r = r + a
    return r


def phi(bd, comp):
    """comp[k] = (c_kkk, {j: c_kjj})"""
    cc = {}
    for k in R3:
        for j in R3:
            fill(cc, (k, j, j), comp[k][j])
    fill(cc, (0, 1, 2), t)
    be_ = S2(a * a for a in bd)
    C_ = S2(a * a for a in cc.values())
    v_ = [S2(cc[k, i, i] * bd[i] for i in R3) for k in R3]
    Qb_ = S2(cc[i, k, l]**2 * bd[i] * bd[i] for i, k, l in cc)
    g_ = S2((cc[i, j, k] * (bd[i] + bd[j] + bd[k]) * q(1, 3))**2 for i, j, k in cc)
    return be_, be_ * C_ * q(12633, 2800) + S2(a * a for a in v_) * q(11, 2) + Qb_ * q(3, 28) - g_ * q(243, 10)


bd = [s * -2, s + d, s - d]
uw = [(u1, w1), (u2, w2), (u3, w3_)]
comp = []
for k in R3:
    i, j = [x_ for x_ in R3 if x_ != k]
    u, w = uw[k]
    comp.append({k: u * -2, i: u + w, j: u - w})
be_, Ph = phi(bd, comp)


def block(sv, dv, u, w):
    return (u * u * (dv * dv * 3621 + sv * sv * 11607) * q(1, 140) + u * w * sv * dv * q(936, 7)
            + w * w * (dv * dv * 1177 + sv * sv * 16371) * q(1, 100))


# for each k: b_k = -2 s_k and (b_i, b_j) = (s_k + d_k, s_k - d_k)
sd = []
for k in R3:
    i, j = [x_ for x_ in R3 if x_ != k]
    sd.append((bd[k] * q(-1, 2), (bd[i] - bd[j]) * q(1, 2)))
rhs = be_ * t * t * q(5457, 200)
for k in R3:
    rhs = rhs + block(sd[k][0], sd[k][1], *uw[k])
need(q(12633, 2800) == q(10953, 2800) + q(3, 5), "12633/2800 = 10953/2800 + 3/5")
need(Ph == rhs, "Phi = (5457/200)|b|^2 c_123^2 + three 2x2 blocks (identity in s,d and the components of c)")
det = (d * d * 3621 + s * s * 11607) * (d * d * 1177 + s * s * 16371) * q(1, 14000) - s * s * d * d * q(468, 7)**2
want = s**4 * q(190018197, 14000) + s * s * d * d * q(7253781, 9800) + d**4 * q(4261917, 14000)
need(det == want, "block determinant = (190018197/14000)s^4 + (7253781/9800)s^2 d^2 + (4261917/14000)d^4")
print("ALL CHECKS FOR THEOREM 1 PASSED")
