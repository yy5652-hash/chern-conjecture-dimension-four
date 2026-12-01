"""Desingularize on radial sectors. Use local/Gram column operations over Q(sqrt(2))."""
from collections import Counter
from fractions import Fraction as F
from math import ceil
import os
os.environ['OMP_NUM_THREADS']='2'
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import cartan4 as P
import radius4 as R
import near4 as N
import check_exact as C
import balanced4
from endpoint4 import Quad

WIDTH=F(1,4096)
BITS=90
Q=1<<48
TDEG=4
UDEG=TDEG+2
MON=[(i,j) for i in range(TDEG+1) for j in range(UDEG+1)]
ROWS=len(C.factor)
DIAG=np.array([i==j for B in C.blocks for j in range(len(B)) for i in range(j+1)])
SV=np.where(DIAG,1.,2**.5)


def pivot_terms(col,order):
    out={}
    for (idx,k),p in col.items():
        if k<=order:continue
        for (i,j,r),v in p.to_dict().items():
            if i+j>=k-order:continue
            key=idx,int(i),int(j)
            a=P.fq(v)
            out[key]=out.get(key,P.ZERO)+(Quad(0,a) if r else Quad(a))
    return {k:v for k,v in out.items() if v}


def subtract(col,pivot,fac):
    w=R.qpoly(fac)
    for key,v in pivot.items():
        res=(col.get(key,R.zero)-w*v)%R.modulus
        if res:col[key]=res
        else:col.pop(key,None)


def regularize(cols):
    # Eliminate constant kernel-kernel terms first. Then eliminate all poles
    # remaining at order zero (including the two directional derivatives).
    pending=list(cols[11:])+list(cols[1:11])
    out=[(0,cols[0])]
    for order in (1,0):
        pivots={}
        remaining=[]
        for col in pending:
            d=pivot_terms(col,order)
            for key,(lead,piv) in pivots.items():
                if key in d:
                    fac=d[key]/lead[key]
                    subtract(col,piv,fac)
                    for i,v in lead.items():
                        a=d.get(i,P.ZERO)-fac*v
                        if a:d[i]=a
                        else:d.pop(i,None)
            if d:
                key=min(d)
                pivots[key]=(d,col)
                out.append((order+1,col))
            else:remaining.append(col)
        pending=remaining
    out.extend((0,c) for c in pending)
    assert len(out)==len(cols)
    print('radial orders of correction columns',dict(Counter(p for p,_ in out[1:])),flush=True)
    return out


def source():
    balanced4.select()
    return regularize(N.project(R.full_model(with_free=True)))


def coefficients(cols,sector):
    # Sectors are (h,z)/d=(1,u),(-1,u),(u,1),(-u,1), d=WIDTH*t.
    # The congruence divides each kernel coordinate by d for t>0.
    powers={i:WIDTH**i for i in range(40)}
    exact=[]
    for order,col in cols:
        terms=[]
        for (dst,k),p in col.items():
            dic={}
            for (x,y,r),v in p.to_dict().items():
                i=int(x+y)+order-k
                assert i>=0
                j=int(y if sector<=1 else x)
                a=P.fq(v)*powers[i]
                if sector%2 and x%2:a=-a
                key=i,j
                dic[key]=dic.get(key,P.ZERO)+(Quad(0,a) if r else Quad(a))
            vals=[];err=F(0)
            for (i,j),(a,b) in dic.items():
                v=(a+b*R.root)*(1<<BITS)
                err+=abs(b)*F(1<<BITS,1<<R.sqrtbits)
                if (i,j) in MON:
                    n=round(v)
                    err+=abs(v-n)
                    if n:vals.append((MON.index((i,j)),n))
                else:err+=abs(v)
            if vals or err:terms.append((int(dst),vals,ceil(err)))
        exact.append(terms)
    return Model(exact)


class Model:
    def __init__(self,exact):
        self.exact=exact
        self.nf=len(exact)
        self.polys=np.zeros((len(MON),ROWS,self.nf))
        for field,col in enumerate(exact):
            for dst,vals,_ in col:
                for m,v in vals:self.polys[m,dst,field]=v/2.**BITS

    def at(self,t,u):
        wt=np.array([float(t)**i*float(u)**j for i,j in MON])
        return (wt@self.polys.reshape(len(MON),-1)).reshape(ROWS,self.nf)

    def polynomial(self,x):
        assert len(x)==self.nf-1 and all(type(v) is int for v in x)
        a=np.zeros((len(MON),ROWS),dtype=object)
        e=[0]*ROWS
        for w,col in zip([Q]+x,self.exact,strict=True):
            if not w:continue
            for dst,vals,err in col:
                for m,v in vals:a[m,dst]+=v*w
                e[dst]+=err*abs(w)
        return a,e


def fit(tables,target=.002):
    import clarabel
    import scipy.sparse as sp
    arr=[table*SV[:,None] for table in tables]
    A=np.vstack([x[:,1:] for x in arr])
    scale=np.max(abs(A),axis=0)
    take=scale>1e-14
    mat=sp.csc_matrix(-A[:,take]/scale[take])
    n=mat.shape[1]
    st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
    st.tol_gap_abs=st.tol_feas=1e-10
    for goal in (target,target*.01):
        rhs=np.concatenate([x[:,0]-goal*DIAG for x in arr])
        sol=clarabel.DefaultSolver(sp.eye(n,format='csc'),np.zeros(n),mat,rhs,
            [clarabel.PSDTriangleConeT(len(B)) for _ in arr for B in C.blocks],st).solve()
        v=np.zeros(len(scale));v[take]=np.array(sol.x)/scale[take]
        if not np.isfinite(v).all():continue
        coeff=[int(round(float(a)*Q)) for a in v]
        if min(min(np.linalg.eigvalsh(C.unpack((x@np.r_[1.,v]/SV)[None,:],b)[0])[0]
                   for b in range(8)) for x in arr)>0:
            return coeff
    return None
