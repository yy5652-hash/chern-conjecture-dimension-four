"""Exact first-order necessary condition at a Cartan jet. Only local project inputs."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json

import check_exact as C
import exactfam as X


class Quad(tuple):
    """a+b sqrt(2), with rational components."""
    def __new__(cls, a=0, b=0):
        if isinstance(a, Quad):
            return a
        return tuple.__new__(cls, (F(a), F(b)))

    def __add__(self, other):
        a,b = Quad(other)
        return Quad(self[0]+a, self[1]+b)
    __radd__ = __add__

    def __neg__(self):
        return Quad(-self[0], -self[1])

    def __sub__(self, other):
        return self + -Quad(other)

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        a,b = Quad(other)
        return Quad(self[0]*a+2*self[1]*b, self[0]*b+self[1]*a)
    __rmul__ = __mul__

    def __truediv__(self, other):
        a,b = Quad(other)
        norm = a*a-2*b*b
        return self * Quad(a/norm, -b/norm)

    def __bool__(self):
        return bool(self[0] or self[1])

    def __pow__(self, n):
        if n < 0:
            return (Quad(1)/self)**(-n)
        result = Quad(1)
        a = self
        while n:
            if n % 2:
                result *= a
            a *= a
            n //= 2
        return result

    def __str__(self):
        return f'({self[0]}) + ({self[1]}) sqrt(2)'


def echelon(rows, variables):
    """Eliminate over Q(sqrt(2)), retaining original row IDs for a rank witness."""
    ids = list(range(len(rows)))
    rows = [list(row) for row in rows]
    pivots = []
    for j in range(variables):
        i = len(pivots)
        k = next((k for k in range(i,len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[i],rows[k] = rows[k],rows[i]
        ids[i],ids[k] = ids[k],ids[i]
        pivot = rows[i][j]
        rows[i] = [x/pivot for x in rows[i]]
        for k,row in enumerate(rows):
            if k != i and row[j]:
                rows[k] = [a-row[j]*b for a,b in zip(row,rows[i])]
        pivots.append(j)
    return rows, pivots, ids[:len(pivots)]


def evaluator(point):
    powers = [[Quad(1), x] for x in point]
    def power(i, n):
        seq = powers[i]
        while len(seq) <= n:
            seq.append(seq[-1]*point[i])
        return seq[n]

    @lru_cache(maxsize=100000)
    def jet(m):
        constant = Quad(1)
        for i,k in m:
            constant *= power(i,k)
        return constant

    def evaluate(poly):
        # Sparse first jet in the 28 free variables. Parameters y,z,e stay fixed.
        buckets = {}
        for raw, scalar in poly.to_dict().items():
            exp=tuple(map(int,raw))
            if exp[1]:
                continue
            factors = tuple((i,k) for i,k in enumerate(exp[3:]) if k)
            zeros = [(i,k) for i,k in factors if not point[i]]
            if sum(k for _,k in zeros)>1:
                continue
            key = (exp[0],exp[2],factors)
            buckets[key] = F(int(scalar.p),int(scalar.q))
        result = [Quad() for _ in range(29)]
        for (y,e,m),scalar in buckets.items():
            a = Quad(0,F(1,2))**y * (scalar / 12**e)
            value = jet(m)
            if value:
                result[0] += a*value
            for i,k in m:
                lower = tuple((j,h-(i==j)) for j,h in m if h>(i==j))
                d = jet(lower)
                if d:
                    result[1+i] += a*k*d
        return result
    return evaluate


def cartan_jet(reverse=False):
    r = Quad(0,F(1,2))
    lam = [1+r,1-r,-1+r,-1-r]
    t = [Quad(1),Quad(),Quad(1,1),Quad()]
    if reverse:
        t.reverse()
    def T(i,j,k):
        return t[6-i-j-k] if len({i,j,k})==3 else Quad()
    def V(i,j,k,l):
        out=Quad()
        for a,b,c in ((i,j,k),(j,i,k),(k,j,i)):
            for m in range(4):
                if m != a:
                    out -= T(l,a,m)*T(m,b,c)/(lam[a]-lam[m])
        return out
    rr=range(4)
    norm=sum(T(*abc)**2 for abc in product(rr,repeat=3))
    rho=Quad(24)
    # Scaling the Cartan T to t0=1 scales V quadratically. Verify all commutators.
    for i,j,k,l in product(rr,repeat=4):
        comm=(lam[i]-lam[j])*(F(1,2)+lam[i]*lam[j])*((i==k and j==l)-(i==l and j==k))
        assert not (V(i,j,k,l)-V(i,j,l,k)-norm/rho*comm)
    initial=t+[Quad()]*24
    ev=evaluator(initial)
    system=[]
    for ix,poly in X.Vs.items():
        row=ev(poly)
        system.append(row[13:]+[rho*V(*ix)-row[0]])
    red,piv,_ = echelon(system,16)
    assert piv==list(range(16)) and all(not row[-1] for row in red[16:])
    return initial[:12]+[row[-1] for row in red[:16]]


def level_identity():
    """A whole invariant level set, with no free local or Gram parameters."""
    f=1-4*X.e
    ff=X.family(('F1','K',0))
    gnorm=X.S_(v**2 for v in X.gradK)
    gk=X.rho**2*X.s**4*X.T2*gnorm
    assert ff[2]==X.rho*X.T2*gnorm
    # Coefficients are constant in the spectrum for each fixed e.
    theta=(f*X.Q(1,144)*ff[0]*X.s**8
           -f*(X.Kd*ff[0]+ff[2])*X.s**6)
    assert -theta-gk==f*X.s**6*(X.Kd-X.s**2*X.Q(1,144))*ff[0]
    print('Exact identity: -Theta-GK vanishes identically on 144 det(lambda)=s^2.')
    print('At S=12: F1(K,0) coefficients 1/216, -1/18. Local and Gram changes zero.')


def check():
    level_identity()
    chart=cartan_jet()
    ev=evaluator(chart)
    data=json.loads(Path('K_x_12_converged.json').read_text(),parse_float=F)
    cols=[]
    weights=iter(data['x'])
    for key in C.family_keys():
        powers=[(1,0)] if C.weight(key)%2 else [(0,0),(0,1)]
        cols.append([key,[[i,j,str(next(weights))] for i,j in powers]])
    assert next(weights,None) is None
    polys=C.make_model(cols)
    local=[ev(p) for p in polys[1:]]
    assert all(not row[0] for row in local)
    # In the unit-spectrum convention the normalized T is T/s, lambda is lambda/sqrt(s).
    # After multiplying by rho^2 * s^11 this gives rho^2 * s^4 * T2 * sum(gradK^2).
    gk=X.rho**2 * X.s**4 * X.T2 * X.S_(v**2 for v in X.gradK)
    cofactor=[X.S_(X.lam[(i+1)%4]*X.lam[(i+2)%4]*X.lam[(i+3)%4]*X.T[i,i,k]
                   for i in range(4)) for k in range(4)]
    assert cofactor==X.gradK and all(not x for x in ev(gk))
    row=ev(polys[0])
    assert not row[0]
    gradients=list(zip(*(v[1:] for v in local)))
    _,piv,_=echelon(gradients,10)
    augmented=[list(a)+[b] for a,b in zip(gradients,row[1:])]
    _,aug,ids=echelon(augmented,11)
    print('chart jet (12 T, 16 unscaled free u)')
    print('; '.join(map(str,chart)))
    print('Theta, all 10 local values, GK and its full free-variable gradient vanish exactly.')
    print('local gradient rank',len(piv),'augmented rank',len(aug))
    if len(aug)>len(piv):
        print('independent free variables:',[X.names[3+i] for i in ids])
        print('columns (zero-based local indices, 10=Theta):',aug)
        minor=[[augmented[i][j] for j in aug] for i in ids]
        for r in minor:
            print(' | '.join(map(str,r)))
        print('Exact first-order obstruction for the saved decimal coefficient vector at S=12.')
    else:
        print('The saved vector meets this necessary condition. Matrix-level and chamber checks remain.')
    print('raw GK chart polynomial verified by cofactor identity')


if __name__=='__main__':
    check()
