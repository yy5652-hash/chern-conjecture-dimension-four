"""Fit and replay a rational/algebraic Gram witness on the single Cartan spectrum."""
import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path

import check_exact as C
import exactfam as X
import numpy as np
from flint import fmpq_mat
from endpoint4 import Quad, cartan_jet

H = F(6**11*4,9)
RR = range(4)
ZERO = Quad()
ONE = Quad(1)
ART = Path('cartan4_witness.json')


def real(x):
    return float(x[0])+2**.5*float(x[1])


def fq(x):
    return F(int(x.p),int(x.q))


def rat(x):
    return f'{x.numerator}/{x.denominator}'


def fiber(p,axis=None):
    """Coefficients in the checker's lifted frame at the exact spectrum, divided by H."""
    a = [ZERO] * len(C.monos)
    indices = {m:i for i,m in enumerate(C.monos)}
    iy,iz=axis if isinstance(axis,tuple) else (int(axis==0),int(axis==1))
    for exp,q in p.to_dict().items():
        if exp[1] != iz or exp[0]<iy:
            continue
        y,_,e=map(int,exp[:3])
        multiplier=comb(y,iy)
        y-=iy
        m=tuple(i for i,n in enumerate(exp[3:]) for _ in range(n))
        v=fq(q)*multiplier*8**sum(i>=12 for i in m)/(12**e*2**((y+1)//2)*H)
        idx=indices[m]
        a[idx]+=Quad(0,v) if y%2 else Quad(v)
    return a


def packed(a):
    out=[ZERO]*C.offsets[-1]
    for i,j in enumerate(C.first):
        out[j]=a[i]*int(C.factor[j])
    return out


def with_slopes(p):
    out=packed(fiber(p))
    _,jets=kernel_rows()
    for axis in (0,1):
        d=packed(fiber(p,axis))
        for jet in jets:
            val=ZERO
            for b,z in enumerate(jet):
                for j,v in enumerate(z):
                    if not v: continue
                    for i,u in enumerate(z[:j+1]):
                        if u: val+=d[C.offsets[b]+j*(j+1)//2+i]*u*v*(1 if i==j else 2)
            out.append(val)
    return out


def all_fields():
    d=json.loads(Path('K_x_12_converged.json').read_text(),parse_float=F)
    x=iter(d['x'])
    columns=[]
    for k in C.family_keys():
        keys=[(1,0)] if C.weight(k)%2 else [(0,0),(0,1)]
        columns.append([k,[[i,j,str(next(x))] for i,j in keys]])
    assert next(x,None) is None
    return columns


def fields(cols):
    polys=C.make_model(cols)
    gk=X.rho**2*X.s**4*X.T2*X.S_(v**2 for v in X.gradK)
    fixed=with_slopes(polys[0]+gk)
    local=[with_slopes(p) for p in polys[1:]]
    grams=[]
    for k,(a,b) in enumerate(zip(C.ref,C.alt)):
        col=[ZERO]*len(fixed)
        col[a]=Quad(int(C.factor[a]))
        col[b]=Quad(-int(C.factor[b]))
        grams.append(col)
    return fixed,local+grams


@lru_cache(maxsize=1)
def kernel_rows():
    rows=[]
    jets=[]
    for reverse in (False,True):
        jet=cartan_jet(reverse)
        jet=jet[:12]+[x/8 for x in jet[12:]]
        zs=[]
        for b,B in enumerate(C.blocks):
            z=[jet[m[0]] if len(m)==1 else jet[m[0]]*jet[m[1]] for m in B]
            zs.append(z)
            if any(z):
                for i in range(len(B)):
                    rows.append([(int(C.offsets[b])+max(i,j)*(max(i,j)+1)//2+min(i,j),a)
                                 for j,a in enumerate(z) if a])
        jets.append(zs)
    rows.extend([[(C.offsets[-1]+i,ONE)] for i in range(4)])
    return rows,jets


def action(rows,col):
    return [sum((a*col[j] for j,a in r if col[j]),ZERO) for r in rows]


def split(col, quadratic):
    out=[v for q in col for v in q]
    return [out, [v for a,b in col for v in (2*b,a)]] if quadratic else [out]


def corrections():
    # Simpler even fields first; remaining columns may be added if needed.
    for k in C.family_keys():
        ff=X.family(k)
        for i,j in ([(1,0)] if C.weight(k)%2 else [(0,0),(0,1)]):
            w=C.weight(k)+3*i+4*j
            pp=ff[0]*X.f3**i*(12*X.Kd)**j
            if i: pp+=ff[1]
            if j: pp+=12*ff[2]
            yield (k,i,j),with_slopes(pp*X.s**((22-w)//2))
        X.DIR=None


def constraint_rref(cols):
    table=fmpq_mat([[C.fq(x) for x in row] for row in zip(*cols)])
    red,rank=table.rref()
    # Retain only nonzero entries for the later exact solve.
    out=[]
    for i in range(rank):
        row={j:fq(red[i,j]) for j in range(red.ncols()) if red[i,j]}
        out.append(row)
    return out


def assign(rows,target):
    a=target[:]
    for row in rows:
        j=min(row)
        if j==len(a):
            raise ArithmeticError('kernel system inconsistent')
        a[j]=-sum((v*(a[k] if k<len(a) else F(1)) for k,v in row.items() if k!=j),F(0))
    return a


def update(cols, changes):
    out=[]
    for k,cc in cols:
        out.append([k,[[i,j,str(F(v)+changes.get((k,i,j),0))] for i,j,v in cc]])
    return out


def numeric_witness(fixed,free,jets):
    import scipy.linalg as la
    import scipy.sparse as sp
    import clarabel
    # Each packed column gives twice the ordinary Gram in every block.
    table=np.array([[real(a) for a in col] for col in [fixed]+free])
    sc=np.maximum(1e-8,np.max(abs(table[1:,:C.offsets[-1]]),axis=1))
    table[1:]/=sc[:,None]
    cones=[];rows=[];rhs=[];eq=list(table[:,C.offsets[-1]:].T)
    for b,B in enumerate(C.blocks):
        z=np.array([[real(a) for a in jet[b]] for jet in jets]).T
        u,s,v=np.linalg.svd(z,full_matrices=True)
        rank=sum(s>1e-9)
        ker=u[:,:rank];basis=u[:,rank:]
        m=C.unpack(table,b)
        if rank:
            eq.extend((m@ker).reshape(len(table),-1).T)
        comp=basis.T@m@basis
        n=len(B)-rank
        i,j=np.tril_indices(n)
        sv=comp[:,i,j]*np.where(i==j,1.,2**.5)
        rows.append(np.column_stack([sv[1:].T,i==j]))
        rhs.extend(-sv[0])
        cones.append(clarabel.PSDTriangleConeT(n))
    eq=np.array(eq)
    # Discard dependent equalities before the floating proposal solve.
    _,r,piv=la.qr(eq[:,1:].T,pivoting=True,mode='economic')
    n=sum(np.abs(r.diagonal())>1e-9)
    eq=eq[piv[:n]]
    rows.append(np.column_stack([eq[:,1:],np.zeros(n)]))
    rhs.extend(-eq[:,0])
    cones.append(clarabel.ZeroConeT(n))
    a=sp.csc_matrix(np.vstack(rows))
    nvar=a.shape[1]
    q=np.zeros(nvar);q[-1]=-1
    st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
    st.tol_gap_abs=st.tol_feas=1e-10
    sol=clarabel.DefaultSolver(sp.csc_matrix((nvar,nvar)),q,a,np.array(rhs),cones,st).solve()
    print('fiber proposal',str(sol.status),'complement margin',sol.x[-1],flush=True)
    return np.array(sol.x[:-1])/sc


def positive(q):
    a,b=q
    if a>=0 and b>=0:return bool(a or b)
    if a<=0 and b<=0:return False
    return a*a>2*b*b if a>0 else 2*b*b>a*a


def verify(cols,w,jets):
    fixed,free=fields(cols)
    m=[-a for a in fixed]
    for t,c in zip(w,free,strict=True):
        for i,a in enumerate(c):
            if a: m[i]-=t*a
    rows,_=kernel_rows()
    assert not any(action(rows,m)), 'exact kernel residual'
    counts=[]
    for b,B in enumerate(C.blocks):
        n=len(B)
        # Restrict to a coordinate complement of the explicitly known kernel.
        z=[[jet[b][i] for i in range(n)] for jet in jets if any(jet[b])]
        from endpoint4 import echelon
        _,piv,_=echelon(z,n)
        ix=[i for i in range(n) if i not in piv]
        M=[[m[C.offsets[b]+max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in ix] for i in ix]
        # Fraction-free leading-minor elimination over the ordered real embedding.
        prev=ONE
        for k in range(len(ix)):
            p=M[k][k]
            if not positive(p):
                raise ArithmeticError(f'nonpositive leading minor in Cartan block {b} at {k+1}')
            for i in range(k+1,len(ix)):
                for j in range(i,len(ix)):
                    M[i][j]=(p*M[i][j]-M[i][k]*M[k][j])/prev
                    M[j][i]=M[i][j]
            prev=p
        counts.append((n,len(piv),len(ix)))
    print('Cartan-only exact block (dimension, nullity, positive rank)',counts,flush=True)
    print('The y and z derivatives of the total form vanish on both Cartan jets.',flush=True)


def design(balanced=False):
    cols=all_fields()
    fixed,free=fields(cols)
    rows,jets=kernel_rows()
    base=[c for v in free for c in split(action(rows,v),True)]
    keys=[];extra=[];basis=[]
    nfree=len(base)
    rhs=split(action(rows,fixed),False)
    for key,col in corrections():
        keys.append(key);extra.extend(split(action(rows,col),False))
        basis.append(col)
        if (not balanced and len(keys)%10==0) or len(keys)==195:
            constraints=constraint_rref(base+extra+rhs)
            if all(min(row)<nfree+len(extra) for row in constraints):
                break
    if balanced:
        residual=[row for row in constraints if min(row)>=nfree]
        Path('cache').mkdir(exist_ok=True)
        Path('cache/cartan4_global_constraints.json').write_text(json.dumps(
            [[str(row.get(nfree+j,F(0))) for j in range(len(keys)+1)] for row in residual]))
        D=fmpq_mat([[C.fq(row.get(nfree+j,F(0))) for j in range(len(keys))] for row in residual])
        rhs=fmpq_mat([[C.fq(-row.get(nfree+len(keys),F(0)))] for row in residual])
        delta=D.transpose()*(D*D.transpose()).solve(rhs)
        rounded=[F(round(fq(delta[j,0])*2**48),2**48) for j in range(len(keys))]
        dx=assign(constraints,[F(0)]*nfree+rounded)[nfree:]
    else:
        dx=assign(constraints,[F(0)]*(nfree+len(extra)))[nfree:]
    changes={k:v for k,v in zip(keys,dx) if v}
    print('exact global corrections',len(changes),'largest',max((abs(float(v)) for v in changes.values()),default=0),flush=True)
    cols=update(cols,changes)
    # Rebuild from the new global coefficients for the numeric proposal.
    for key,col in zip(keys,basis):
        if key in changes:
            fixed=[a+changes[key]*b for a,b in zip(fixed,col)]
    w=numeric_witness(fixed,free,jets)
    exact=constraint_rref(base+split(action(rows,fixed),False))
    sol=assign(exact,[v for t in w for v in (F(round(t*2**44),2**44),F(0))])
    w=[Quad(*sol[i:i+2]) for i in range(0,len(sol),2)]
    verify(cols,w,jets)
    out={'S':'12/1','y':'sqrt(2)/2','z':'0/1','c':'1/1',
         'corrections':[[k,i,j,str(v)] for (k,i,j),v in changes.items()],
         'witness':[[str(a),str(b)] for a,b in w]}
    ART.write_text(json.dumps(out,separators=(',',':'))+'\n')


def replay():
    d=json.loads(ART.read_text())
    assert [d[k] for k in ('S','y','z','c')]==['12/1','sqrt(2)/2','0/1','1/1']
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in d['corrections']}
    assert len(changes)==len(d['corrections'])
    cols=all_fields()
    assert set(changes)<={(k,i,j) for k,cc in cols for i,j,_ in cc}
    verify(update(cols,changes),[Quad(F(a),F(b)) for a,b in d['witness']],kernel_rows()[1])


if __name__=='__main__':
    if not __debug__:raise SystemExit('requires exact guards')
    p=argparse.ArgumentParser()
    p.add_argument('--design',action='store_true')
    if p.parse_args().design: design()
    else: replay()
