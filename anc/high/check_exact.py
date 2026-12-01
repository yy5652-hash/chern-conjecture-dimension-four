#!/usr/bin/env python3
"""Replay the rational prism certificate. Dependencies: numpy and python-flint."""
import os
if not __debug__:
    raise SystemExit('check_exact.py refuses python -O: exact guards must be enabled')
os.environ.setdefault('OMP_NUM_THREADS','2')
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[key]='1'
"""Weight W(k) of each exact family polynomial (copied from chern_s5_verify/exa_eval.py, verified there):
exact component q (0: rho^2 r^W div, 1: rho^2 r^(W+3) X.grad f3, 2: rho^2 r^(W+4) X.grad det) / (rho^2 r^(W+(0,3,4)[q])) = numeric."""
def weight(k):
    ph = lambda K: 2+sum(K[1:]) if K[0] == 'T' else K[1]+(4 if K[2] == 'f' else 5)+K[3]
    wv = lambda f, q: (4 if f == 'f' else 5)+q
    t_ = k[0]
    if t_ == 'F1': return wv(k[1], k[2])+1
    if t_ == 'Va': return 3+ph(k[1])+1
    if t_ == 'Vb': return 4+ph(k[1])+1
    if t_ == 'Nu': return 3+k[1]+ph(k[2])+1
    c = k[1]
    return 1+{'al': lambda: wv(c[1], c[2])+4+sum(c[3]), 'ep': lambda: wv(c[1], c[2])+wv(c[3], 0)+wv(c[4], c[5]),
              'be': lambda: 2+c[1]+wv(c[2], c[3])+wv(c[4], c[5]), 'ga': lambda: 6+sum(c[1:]),
              'de': lambda: 4+c[1]+c[2]+c[3]+wv(c[4], c[5])}[c[0]]()
"""Exact construction of the input polynomial and its Bernstein coefficients."""
from itertools import combinations, combinations_with_replacement, product
from math import comb, lcm
from fractions import Fraction
from functools import lru_cache
from flint import fmpq, fmpz_mat, fmpq_mpoly_ctx
import numpy as np
import exactfam as X

# Blocks for the characters of the coordinate reflection group.
tm = [15 ^ (1 << i) for i in range(4)] + [1 << i for i in range(4) for _ in range(2)]
um = [0]*3 + [(1<<i)|(1<<j) for i,j in combinations(range(4),2) for _ in range(2)] + [15]
blocks = [[(i,j) for i,j in combinations_with_replacement(range(12),2) if tm[i]^tm[j]==m]
          + [(12+i,) for i,c in enumerate(um) if c==m] for m in sorted(set(um))]
mono = {}
for b,B in enumerate(blocks):
    for i,j in combinations_with_replacement(range(len(B)),2):
        mono.setdefault(tuple(sorted(B[i]+B[j])),[]).append((b,i,j))
monos=list(mono)
D=26
inds=[(i,j,D-i-j) for i in range(D+1) for j in range(D-i+1)]
def multi(a):
    return comb(sum(a),a[0])*comb(sum(a[1:]),a[1])
def fq(v):
    v=Fraction(v)
    return fmpq(v.numerator,v.denominator)
def deep_tuple(k):
    return tuple(map(deep_tuple,k)) if isinstance(k,list) else k
def family_keys():
    """Degree-one abceghkq, using the tensor indices of exactfam.family."""
    fg=('f','K')
    fg_pairs=(('f','f'),('f','K'),('K','K'))
    small=range(2)
    powers=[p for p in combinations_with_replacement(range(4),3) if 0<sum(p)<=3]
    keys=[('F1',f,q) for f in fg for q in range(4)]
    keys.extend((name,('T',)+p) for name in ('Va','Vb') for p in powers)
    cubic=[('al',f,q,p) for f in fg for q in small for p in powers]
    cubic.extend(('be',a,f,b,g,c) for a in small for f,g in fg_pairs
                 for b in small for c in small if f!=g or c>=b)
    cubic.extend(('ga',a,b,c,d,e) for a,b,c,d,e in product(small,repeat=5)
                 if e<=d and a+b+c+d+e<=3)
    cubic.extend(('de',a,b,c,f,d) for a,b,c in product(small,repeat=3)
                 for f in fg for d in small if a+b+c+d<=2)
    cubic.extend(('ep',f,a,g,k,c) for f in fg for a in small for g,k in fg_pairs for c in small)
    return keys+[('TTT',k) for k in cubic]

def make_model(columns):
    assert [deep_tuple(key) for key,_ in columns]==family_keys(), 'different family list'
    assert X.selfcheck()
    total=X.ZERO
    for key,cc in columns:
        key=deep_tuple(key)
        parity=weight(key)%2
        assert all(type(i)==int and type(j)==int for i,j,x in cc)
        assert [(i,j) for i,j,x in cc]==([(1,0)] if parity else [(0,0),(0,1)])
        F=X.family(key)
        for i,j,x in cc:
            W=weight(key)+3*i+4*j
            assert i>=0 and j>=0 and i+j<=1 and W<=22 and W%2==0
            p=F[0]*X.f3**i*(12*X.Kd)**j
            if i: p+=F[1]
            if j: p+=12*F[2]
            total+=fq(x)*p*X.s**((22-W)//2)
        X.DIR=None
    loc=[p*X.s**(8 if k==0 else 7) for k,p in enumerate(X.localfam())]
    return [total]+loc
ctx=fmpq_mpoly_ctx.get(('y','z','e'))
Y,Z,E=ctx.gens()
def flatten(polys):
    # Scale coordinates of every free u by 8 (constant congruence).
    entries=[]; fields=[]
    for f,p in enumerate(polys):
        dd={}
        for ex,q in p.to_dict().items():
            m=tuple(i for i,n in enumerate(ex[3:]) for _ in range(n))
            assert m in mono
            dd.setdefault(m,{})[ex[:3]]=q*8**sum(v>=12 for v in m)
        for m,d in dd.items():
            fields.append((f,monos.index(m))); entries.append(d)
    H=(4*(1+Y**2+Z**2))**11*(1-4*E)**2
    entries.append(H.to_dict());fields.append((11,0))
    return entries,np.array(fields)
@lru_cache(maxsize=1)
def spatial_transform():
    # Column (p,q) of the transform: (b+c)^p c^q (a+b+c)^(D-p-q).
    powers=[(p,q) for p in range(D+1) for q in range(D+1-p)]
    vals=[]
    for p,q in powers:
        for i,j,k in inds:
            # choose i factors a from the D-p-q free factors, then j factors b.
            vals.append(comb(D-p-q,i)*comb(D-q-i,j) if i<=D-p-q and j<=D-q-i else 0)
    return powers,fmpz_mat(len(powers),len(inds),vals)
def root_net(entries,elo,ehi,precision=14,guard=0):
    """Round Bernstein controls to nearest integers after multiplying by 2^precision.
    Projective chart uses weights (1,3/4,5/8) at (0,0),(1,0),(1,1).
    The common positive homogeneous denominator has degree D."""
    powers,M=spatial_transform()
    pi={p:i for i,p in enumerate(powers)}
    sd=[Fraction(3,4)**j*Fraction(5,8)**k*2**(precision+guard)/multi((i,j,k)) for i,j,k in inds]
    ev=[[Fraction(1),elo,elo**2],[Fraction(1),(elo+ehi)/2,elo*ehi],[Fraction(1),ehi,ehi**2]]
    out=np.empty((len(inds),3,len(entries)),dtype=np.int64)
    if guard: low=np.empty_like(out)
    for first in range(0,len(entries),80):
        batch=entries[first:first+80]
        den=lcm(*(int(v.q) for d in batch for v in d.values()))
        arr=[0]*(len(batch)*3*len(powers))
        for row,d in enumerate(batch):
            for (p,q,e),v in d.items():
                assert e<=2 and p+q<=D
                arr[(row*3+e)*len(powers)+pi[p,q]]=int(v.p)*(den//int(v.q))
        V=fmpz_mat(len(batch)*3,len(powers),arr)*M
        for t,w in enumerate(ev):
            wd=lcm(*(v.denominator for v in w))
            w0,w1,w2=[int(v*wd) for v in w]
            for a,r in enumerate(sd):
                denom=wd*den*r.denominator
                for row in range(len(batch)):
                    val=(int(V[3*row,a])*w0+int(V[3*row+1,a])*w1+int(V[3*row+2,a])*w2)*r.numerator
                    n=(2*val+denom)//(2*denom)
                    if guard:
                        n,tail=divmod(n,1<<guard)
                        low[a,t,first+row]=tail
                    assert abs(n)<2**57
                    out[a,t,first+row]=n
    return (out,low) if guard else out
"""Dyadic covers and tensor Bernstein products for a triangle times an interval."""
import numpy as np
from fractions import Fraction
from functools import lru_cache
from itertools import product
I={a:n for n,a in enumerate(inds)}
O=[(i,j,D+1-i-j) for i in range(D+2) for j in range(D+2-i)]
# Ordinary matrix entry is half the coefficient for off-diagonals.
# Store twice the Gram until testing PD.
places=[(m,loc[0]) for m,loc in enumerate(mono.values())]
shifts=[(loc[0],q) for loc in mono.values() for q in loc[1:]]
K=len(shifts)
verts0=((1,0,0),(0,1,0),(0,0,1))
def children(vs,axis):
    if axis==3: return vs,vs
    a,b=(axis+1)%3,(axis+2)%3
    mid=tuple((Fraction(x)+y)/2 for x,y in zip(vs[a],vs[b]))
    vv=list(vs);vv[b]=mid
    ww=list(vs);ww[a]=mid
    return tuple(vv),tuple(ww)
@lru_cache(maxsize=3)
def split_idx(axis):
    a,b=(axis+1)%3,(axis+2)%3
    r=[]
    for step in range(1,D+1):
        old=[];adj=[];lidx=[];ls=[];ridx=[];rs=[]
        for k,ix in enumerate(inds):
            if ix[a]<step:continue
            j=list(ix);j[a]-=1;j[b]+=1
            old.append(k);adj.append(I[tuple(j)])
            if ix[a]==step:
                ridx.append(k);rs.append(k)
            if ix[b]==0:
                j=list(ix);j[a]-=step;j[b]+=step
                lidx.append(I[tuple(j)]);ls.append(k)
        r.append(tuple(np.array(x) for x in (old,adj,lidx,ls,ridx,rs)))
    return r
def midpoint(a,b):
    return (a+b)//2
def child_nets(net,axis):
    if axis==3:
        ab=midpoint(net[:,0],net[:,1]);bc=midpoint(net[:,1],net[:,2]);cen=midpoint(ab,bc)
        return (np.stack([net[:,0],ab,cen],1),np.stack([cen,bc,net[:,2]],1))
    # A sequence of dyadic de Casteljau averages, separately on each
    # line with fixed exponent at the unchanged vertex.
    L=net.copy();R=net.copy();cur=net.copy()
    for old,adj,li,ls,ri,rs in split_idx(axis):
        cur[old]=midpoint(cur[old],cur[adj]);L[li]=cur[ls];R[ri]=cur[rs]
    return L,R
def locations(fields):
    return [(np.flatnonzero(fields[:,0]==n),fields[fields[:,0]==n,1]) for n in range(12)]
@lru_cache(maxsize=6)
def src(v,t):
    oo=[];ii=[];weights=[]
    for oi,a in enumerate(O):
        if a[v]==0:continue
        b=list(a);b[v]-=1
        for et in range(4):
            ew=et if t else 3-et
            if ew:
                oo.append(oi*4+et);ii.append(I[tuple(b)]*3+et-t);weights.append(a[v]*ew)
    return np.array(oo),np.array(ii),np.array(weights)
# Matrix assembly: first occurrence stores coefficient; each Gram
# kernel coordinate adds at the first and subtracts at its alternate.
def layout():
    offsets=np.cumsum([0]+[len(B)*(len(B)+1)//2 for B in blocks])
    def idx(pos):
        b,i,j=pos
        return offsets[b]+j*(j+1)//2+i
    first=np.array([idx(p) for _,p in places])
    alt=np.array([idx(q) for p,q in shifts]); ref=np.array([idx(p) for p,q in shifts])
    factor=np.array([2 if i==j else 1 for B in blocks for j in range(len(B)) for i in range(j+1)])
    return offsets,first,alt,ref,factor
offsets,first,alt,ref,factor=layout()
def gram_poly(g):
    out=np.zeros(offsets[-1],dtype=g.dtype)
    out[alt]=-g; np.add.at(out,ref,g)
    return out
def unpack(A,b):
    dim=len(blocks[b]);i,j=np.tril_indices(dim)
    M=np.empty((len(A),dim,dim),dtype=A.dtype)
    M[:,i,j]=M[:,j,i]=A[:,offsets[b]:offsets[b+1]]
    return M
Q=2**22
INTMAX=2**63-1
def magnitude(a):
    return max(abs(int(a.min())),abs(int(a.max())))
def down_product(n,p):
    # floor(n*p/Q) for int64 scalar or broadcast arrays. Each intermediate
    # is bounded before multiplication, including the sum of the two terms.
    a,b=magnitude(n),magnitude(np.asarray(p))
    assert ((a//Q+1)*b + b+1)<INTMAX and (Q-1)*b<INTMAX
    return (n//Q)*p+((n%Q)*p//Q)
def get_matrices(net,locs,ws,neterr):
    net=net.reshape((-1,net.shape[-1]))
    acc=np.zeros((len(O)*4,offsets[-1]),dtype=np.int64)
    err=0
    field_max=[magnitude(net[:,ii]) for ii,mi in locs]
    for v,t in product(range(3),range(2)):
        w=ws[v,t]
        g=gram_poly(w[10:])
        spread=sum(abs(int(p)) for p in w[10:])
        assert spread<INTMAX//2
        coeff_bound=Q+sum(abs(int(x)) for x in w[:10])+magnitude(g)
        limit=field_max[0]+sum((x*abs(int(p))+Q-1)//Q for x,p in zip(field_max[1:11],w[:10]))
        limit+=(field_max[11]*magnitude(g)+Q-1)//Q
        assert 2*limit+20 < INTMAX//2
        c=np.zeros((len(net),len(monos)),dtype=np.int64)
        for n,(ii,mi) in enumerate(locs[:11]):
            vals=net[:,ii]
            c[:,mi]+=vals if n==0 else down_product(vals,w[n-1])
        mat=down_product(net[:,locs[-1][0]],g[None,:])
        mat[:,first]+=c
        mat*= -factor
        oo,ii,wt=src(v,t)
        # Divide before multiplication to bound all intermediate values.
        dv=(D+1)*3
        A=mat[ii]
        acc[oo]+=(A//dv)*wt[:,None]+((A%dv)*wt[:,None]//dv)
        err=max(err,(2*neterr*coeff_bound+Q-1)//Q+22)
    # Each control is a convex average of the six terms; floor at most 6 times.
    return acc,err+6
def positive(A,err):
    # Checking all blocks against unrestricted, independent entry errors.
    for b,B in enumerate(blocks):
        M=unpack(A,b);n=len(B);idx=np.arange(n)
        assert err>=0 and magnitude(M)+n*err<INTMAX//2
        M[:,idx,idx]-=n*err
        # Choose a power of two by an exact bit length. All entries in the
        # scaled integer matrix have modulus <= 2^49. Right shifts incur
        # <1 error per entry, covered by n times the identity.
        mx=magnitude(M)
        if mx==0:return False
        bits=mx.bit_length()-49
        if bits>0:
            M=M>>bits; M[:,idx,idx]-=n
        else: M=M<<(-bits)
        # Floating point only proposes integer square factors. An invalid
        # proposal has no effect on acceptance.
        def attempt(batch,delta):
            F=batch.astype(float)
            F[:,idx,idx]-=delta
            # Handle a mixture of feasible/infeasible slices without exception.
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                L=np.zeros_like(F)
                for i in range(n):
                    diag=F[:,i,i]-np.sum(L[:,i,:i]**2,axis=1)
                    L[:,i,i]=np.sqrt(np.maximum(diag,0))
                    L[:,i+1:,i]=(F[:,i+1:,i]-np.sum(L[:,i+1:,:i]*L[:,i:i+1,:i],axis=2))/L[:,i:i+1,i]
            valid=np.all(np.isfinite(L)&(np.abs(L)<2**26),axis=(1,2))
            passed=np.zeros(len(batch),dtype=bool)
            if valid.any():
                T=np.rint(L[valid]).astype(np.int64)
                # n<=19, |T|<=2^26, hence product and absolute row sums fit int64.
                R=batch[valid]-T@T.transpose(0,2,1)
                diag=np.diagonal(R,axis1=1,axis2=2).copy()
                R[:,idx,idx]=0
                passed[valid]=np.all(diag>np.abs(R).sum(axis=2),axis=1)
            return passed
        left=M
        for shift in (2**34,2**31,2**29):
            good=attempt(left,shift)
            if good.all():break
            left=left[~good]
        else:
            # Exact fallback for very ill-conditioned positive matrices.
            from flint import fmpz_mat
            for m in left:
                for k in range(1,n+1):
                    if fmpz_mat(m[:k,:k].tolist()).det()<=0:return False
    return True
"""Integer Gram-kernel adjustments proposed by a local weighted least squares."""
# Symmetric entry vector with ordinary (unweighted) upper triangle.
def lift(A,err,spatial=False):
    corners=np.array([O.index(tuple((D+1)*int(i==j) for i in range(3))) for j in range(3)])
    if spatial:
        anchor=A[corners].astype(float)
        norm=np.max(np.abs(anchor),axis=1)
    else:
        raw=A.reshape(len(O),4,-1)
        anchor=raw[corners[:,None],np.array([0,3])[None,:],:].astype(float)
        norm=np.max(np.abs(anchor),axis=2)
    # A common scalar per anchor improves the proposals on cells with varying size.
    if np.min(norm)<=0:return False
    ss=np.max(np.abs(A),axis=1)
    if np.any(ss<=0):return False
    if spatial:
        centers=(np.array(O)/(D+1))@(anchor/norm[:,None])
    else:
        basis=np.einsum('ia,jb->ijab',np.array(O)/(D+1),np.array([[1-t/3,t/3] for t in range(4)]))
        centers=basis.reshape(-1,6)@(anchor/norm[:,:,None]).reshape(6,-1)
    G=centers.mean(0)
    # K maps a free coefficient into signed twice-Gram entries.
    wm=np.zeros((offsets[-1],len(shifts)))
    wm[ref,np.arange(len(shifts))]=factor[ref]
    wm[alt,np.arange(len(shifts))]=-factor[alt]
    # Weighted normal equations. Every product in this part is proposal only.
    rows=np.zeros((len(shifts),offsets[-1]))
    for b,B in enumerate(blocks):
        M=unpack(G[None,:],b)[0]
        try: H=np.linalg.inv(M)
        except np.linalg.LinAlgError:return False
        i,j=np.tril_indices(len(B))
        z=H[None,:,:]@unpack(wm.T,b)@H[None,:,:]
        rows[:,offsets[b]:offsets[b+1]]=z[:,i,j]*np.where(i==j,1.,2.)
    try:
        rhs=(centers-A/ss[:,None])@rows.T
        adjust=np.linalg.solve(rows@wm,rhs.T).T*ss[:,None]
    except np.linalg.LinAlgError:return False
    if not np.all(np.isfinite(adjust)) or np.max(np.abs(adjust))>=2**54:return False
    delta=np.rint(adjust).astype(np.int64)
    # The proposed delta is now an arbitrary integer polynomial kernel per
    # Bernstein coefficient. Only these integer operations authorize success.
    if magnitude(delta)*len(shifts)*2+magnitude(A)>=INTMAX//2:return False
    C=A.copy()
    C[:,alt]-=delta*factor[alt]
    for k,f in enumerate(ref): C[:,f]+=delta[:,k]*factor[f]
    return positive(C,err)
from flint import fmpq_mat
def values_at(entries,fields,point):
    powers=[[v**k for k in range(D+1)] for v in map(fq,point)]
    out=[[fmpq(0) for m in monos] for _ in range(11)]
    for d,(f,m) in zip(entries,fields):
        if f!=11:
            out[f][m]=sum((q*powers[0][i]*powers[1][j]*powers[2][k] for (i,j,k),q in d.items()), fmpq(0))
    return out
def moment_matrices(m):
    index={key:i for i,key in enumerate(monos)}
    return [fmpq_mat([[m[index[tuple(sorted(v+w))]] for w in B] for v in B]) for B in blocks]
def test_separator(rows,m):
    assert len(m)==len(monos)
    val=[sum((a*b for a,b in zip(r,m)),fmpq(0)) for r in rows]
    assert all(v==0 for v in val[1:]) and val[0]>0, 'dual does not separate'
    for M in moment_matrices(m):
        for k in range(1,M.nrows()+1):
            assert fmpq_mat([[M[i,j] for j in range(k)] for i in range(k)]).det()>0, 'moment block not positive definite'
    return val[0]
def rational(s):
    import re
    if type(s)!=str or not re.fullmatch(r'-?(?:0|[1-9][0-9]*)/[1-9][0-9]*',s):
        raise ValueError('expected rational p/q, got '+repr(s))
    return Fraction(s)

def interval(bounds):
    lower,upper=bounds
    lo=rational(lower)
    hi=None if upper is None else rational(upper)
    if lo<=4 or (hi is not None and lo>=hi):
        raise ValueError('degenerate or out-of-domain interval')
    return lo,hi

def label(lo,hi):
    return f'[{lo},+infinity)' if hi is None else f'[{lo},{hi}]'

def check_cover(cov,entries,fields):
    lo,hi=interval(cov['S'])
    es=(Fraction(0) if hi is None else 1/hi,1/lo)
    precision=cov.get("precision",14)
    if type(precision)!=int or not 14<=precision<=22: raise ValueError("invalid fixed-point precision")
    net=root_net(entries,*es,precision)
    locs=locations(fields)
    wmap=cov['witnesses'];used=set();ws={}
    def lookup(v,e):
        k=','.join(f'{x.numerator}/{x.denominator}' for x in (*v,e))
        used.add(k)
        if k not in ws:
            raw=[rational(s)*Q for s in wmap[k]]
            if len(raw)!=10+len(shifts) or any(a.denominator!=1 or abs(a)>2**39 for a in raw):
                raise ValueError('invalid dyadic witness at '+k)
            ws[k]=np.array([int(a) for a in raw],dtype=np.int64)
        return ws[k]
    def visit(node,n,vs,es,err,path):
        if type(node) is int and node in (1,2):
            w=np.array([[lookup(v,e) for e in es] for v in vs])
            c,bound=get_matrices(n,locs,w,err)
            if not (positive(c,bound) if node==1 else lift(c,bound)):
                raise ArithmeticError(f'nonpositive or uncertified block on S=[{lo},{hi}], path {path}')
            return 1
        if type(node)!=list or len(node)!=3 or type(node[0]) is not int or node[0] not in range(4):
            raise ValueError('missing child or invalid axis at '+path)
        axis=node[0];vv=children(vs,axis);nn=child_nets(n,axis)
        mid=sum(es)/2; ee=((es[0],mid),(mid,es[1])) if axis==3 else (es,es)
        return sum(visit(node[k+1],nn[k],vv[k],ee[k],err+(2 if axis==3 else D),path+str(k)) for k in (0,1))
    count=visit(cov['tree'],net,verts0,es,1,'')
    if used!=set(wmap): raise ValueError('extraneous vertex data')
    return lo,hi,count

def main():
    import json,platform,resource,sys,time
    from pathlib import Path
    import flint
    started=time.monotonic()
    print(f'Python {platform.python_version()}, numpy {np.__version__}, python-flint {flint.__version__}',flush=True)
    base=Path(__file__).resolve().parent
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    choices=['certificate.json','certificate2.json']+[p.name for p in sorted(base.glob('certificate[34]_*.json'))]
    window_files={f'certificate5_{side}.json':side for side in ('L','R')}
    parser.add_argument('--manifest',choices=choices+list(window_files),default='certificate.json')
    name=parser.parse_args().manifest
    if name in window_files:
        from window5 import run
        run(window_files[name],False)
        return
    manifest=json.loads((base/name).read_text())
    if name.startswith(('certificate3_','certificate4_')) and len(manifest['slabs'])!=1:
        raise ValueError('expected a single frozen-vector slab')
    total=0;end=None
    active=None
    for slab in manifest['slabs']:
        if active!=slab['coefficients']:
            active=slab['coefficients']
            cols=json.loads((base/active).read_text())
            for _,weights in cols:
                for _,_,x in weights: rational(x)
            entries,fields=flatten(make_model(cols))
        cov=json.loads((base/slab['cover']).read_text())
        lo,hi,n=check_cover(cov,entries,fields)
        if total and lo!=end: raise ValueError('slabs do not meet')
        if not total: start=lo
        end=hi;total+=n
        print(f'{n} prisms, all 8 blocks at every control, S in {label(lo,hi)}',flush=True)
    if (start,end)!=interval(manifest['S']):
        raise ValueError('incomplete interval')
    if name=='certificate.json' and start!=8:
        raise ValueError('original cover must start at 8')
    if name=='certificate2.json' and not (12<start<Fraction(121,10)<end and
            all(slab['coefficients']==active for slab in manifest['slabs'])):
        raise ValueError('expected one frozen vector on an interval above 12 containing 121/10 in its interior')
    if 'fixed_vector_obstruction' in manifest:
        ob=json.loads((base/manifest['fixed_vector_obstruction']).read_text())
        y,z,S=map(rational,(ob['y'],ob['z'],ob['S']))
        if not 0<=z<=y<=1 or S<=end or ob['coefficients']!=active:
            raise ValueError('wrong spectrum or coefficient vector for dual obstruction')
        rows=values_at(entries,fields,(y,z,1/S))
        test_separator(rows,[fq(rational(x)) for x in ob['moments']])
        print(f'Fixed final coefficient vector excluded at S={S}, (y,z)=({y},{z}), by an exact dual separator',flush=True)
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    mib=rss/(2**20 if sys.platform=='darwin' else 1024)
    print(f'Replay {time.monotonic()-started:.1f} seconds, peak resident memory {mib:.1f} MiB',flush=True)
    print(f'ALL {total} PIECES CERTIFIED for S in {label(start,end)}',flush=True)
if __name__=='__main__': main()
