"""Exact, explicit Cartan neighbourhood by cancelling the kernel factors in the full polynomial."""
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
import json

import numpy as np
from flint import fmpz_mat
import cartan4 as P
import schur4 as S
import check_exact as C
import exactfam as X
from endpoint4 import Quad, echelon

ctx=C.ctx
h,z,r=ctx.gens()
unit=ctx.constant(1)
zero=ctx.constant(0)
modulus=r*r-2
sqrtbits=256
precision=80
root=F(isqrt(2 << (2*sqrtbits)),1<<sqrtbits)


def qpoly(q):
    return ctx.constant(C.fq(q[0]))+r*C.fq(q[1])


def full_model(with_free=False):
    d=json.loads(P.ART.read_text())
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in d['corrections']}
    polys=C.make_model(P.update(P.all_fields(),changes))
    polys[0]+=X.rho**2*X.s**4*X.T2*X.S_(v*v for v in X.gradK)
    entries,fields=C.flatten(polys)
    sr=json.loads(S.ART.read_text())
    heads=[d['witness']]+sr['w']
    w=[sum((qpoly(Quad(F(a),F(b)))*h**i*z**j for (i,j),(a,b) in zip(S.DIRECTIONS,vals,strict=True)),zero)
       for vals in zip(*heads,strict=True)]
    assert len(w)==10+C.K
    monos=[zero for _ in C.monos]
    local=[[zero for _ in C.factor] for _ in range(10)] if with_free else None
    for entry,(field,m) in zip(entries,fields):
        if field==11:continue
        p=ctx.from_dict(entry).compose(h+r*C.fq(F(1,2)),z,unit*C.fq(F(1,12)))%modulus
        if with_free and field:
            j=C.first[m]
            local[field-1][j]=-p*C.fq(F(int(C.factor[j]),1)/P.H)
        monos[m]+=p if field==0 else (p*w[field-1])%modulus
    packed=[zero for _ in C.factor]
    for i,j in enumerate(C.first):
        packed[j]=-monos[i]*C.fq(F(int(C.factor[j]),1)/P.H)
    for j,(a,b) in enumerate(zip(C.ref,C.alt)):
        packed[a]-=int(C.factor[a])*w[10+j]
        packed[b]+=int(C.factor[b])*w[10+j]
        if with_free:
            col=[zero]*len(C.factor)
            col[a]=ctx.constant(-int(C.factor[a]));col[b]=ctx.constant(int(C.factor[b]))
            local.append(col)
    if with_free:return [packed]+local
    return packed,[Quad(F(a),F(b)) for a,b in sr['skew']]


def divide(p,g):
    q,rem=divmod(p,g)
    assert not rem
    return q


def dilations(packed,skews):
    """For each block, congruence on (v,h u,z u) recovers the complete original block."""
    _,jets=P.kernel_rows()
    skew=iter(skews)
    for b,B in enumerate(C.blocks):
        n=len(B)
        nulls=[jet[b] for jet in jets if any(jet[b])]
        _,piv,ids=echelon(nulls,n)
        comp=[[(i,unit)] for i in range(n) if i not in piv]
        ker=[[(i,qpoly(a)) for i,a in enumerate(nulls[j]) if a] for j in ids]
        m=len(comp);k=len(ker);nn=m+2*k
        out=[[zero for _ in range(nn)] for _ in range(nn)]
        def block(u,v):
            return sum((x*y*packed[C.offsets[b]+max(i,j)*(max(i,j)+1)//2+min(i,j)]
                        for i,x in u for j,y in v),zero)%modulus
        for i,u in enumerate(comp):
            for j in range(i+1):
                out[i][j]=out[j][i]=block(u,comp[j])
            for j,v in enumerate(ker):
                p=block(u,v);p0=p.compose(zero,z,r)
                out[i][m+j]=out[m+j][i]=divide(p-p0,h)
                out[i][m+k+j]=out[m+k+j][i]=divide(p0,z)
        for i,u in enumerate(ker):
            for j in range(i+1):
                p=block(u,ker[j])
                p0=p.compose(zero,z,r)
                dx=divide(p-p0,h)
                dx0=dx.compose(zero,z,r)
                xx=divide(dx-dx0,h)
                zz=divide(p0,z*z)
                cross=divide(dx0,2*z)
                out[m+i][m+j]=out[m+j][m+i]=xx
                out[m+k+i][m+k+j]=out[m+k+j][m+k+i]=zz
                t=qpoly(next(skew)) if i>j else zero
                out[m+i][m+k+j]=out[m+k+j][m+i]=cross+t
                out[m+j][m+k+i]=out[m+k+i][m+j]=cross-t
                assert h*h*xx+2*h*z*cross+z*z*zz==p
        yield b,out
    assert next(skew,None) is None


def rounded(q):
    """Return integer centre and exact entrywise error after scaling by 2^precision."""
    a,b=q
    mid=(a+b*root)*(1<<precision)
    n=mid.numerator//mid.denominator
    extra=abs(b)*F(1<<precision,1<<sqrtbits)
    return n,1+(extra.numerator+extra.denominator-1)//extra.denominator


def check_block(M):
    n=len(M)
    coeff={}
    for i,row in enumerate(M):
        for j,p in enumerate(row[:i+1]):
            qs={}
            for ex,q in p.to_dict().items():
                a,b,c=map(int,ex)
                assert c<=1
                qs.setdefault((a,b),[F(0),F(0)])[c]=P.fq(q)
            for ix,v in qs.items():
                if ix not in coeff:coeff[ix]=([0]*(n*n),0)
                tab,err=coeff[ix];val,rad=rounded(v)
                tab[i*n+j]=tab[j*n+i]=val
                coeff[ix]=(tab,max(err,rad))
    a=np.array(coeff[0,0][0],float).reshape(n,n)/2.**precision
    # Floating point selects a rational change of basis. Only integer inequalities accept it.
    U=np.rint(np.linalg.inv(np.linalg.cholesky(a))*(2.**36))
    assert np.isfinite(U).all() and np.max(abs(U))<2**52
    U=fmpz_mat([[int(x) for x in row] for row in U])
    sums=[sum(abs(int(U[i,j])) for j in range(n)) for i in range(n)]
    tot=sum(sums)
    g=None;bydegree=defaultdict(lambda:[0]*n)
    for ix,(values,err) in coeff.items():
        A=U*fmpz_mat(n,n,values)*U.transpose()
        bounds=[sum(abs(int(A[i,j])) for j in range(n))+sums[i]*tot*err for i in range(n)]
        if ix==(0,0):
            g=min(2*int(A[i,i])-bounds[i] for i in range(n))
            assert g>0,'constant enclosure failed'
        else:
            bound=bydegree[sum(ix)]
            for i in range(n):bound[i]+=bounds[i]
    degree=max(bydegree,default=0)
    for k in range(1,150):
        if all(sum(vals[i] << (k*(degree-d)) for d,vals in bydegree.items()) < g << (k*degree)
               for i in range(n)):
            return k
    raise ArithmeticError('radius search failed')


def main():
    packed,skews=full_model()
    exponents=[]
    for b,M in dilations(packed,skews):
        k=check_block(M);exponents.append(k)
        print('block',b,'dimension',len(M),'certified radius 2^-'+str(k),flush=True)
    k=max(exponents)
    print('EXACT Cartan square at S=12: |y-sqrt(2)/2| and |z| <=',F(1,2**k),flush=True)


if __name__=='__main__':main()
