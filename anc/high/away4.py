"""Check the same Cartan-repaired global coefficients away from the singular fibre."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
import check_exact as C
import exactfam as X
import cartan4 as P
from cartan4 import rat
from flint import fmpq_mat

ART=Path('cartan4_away_obstruction.json')


def model():
    d=json.loads(P.ART.read_text())
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in d['corrections']}
    polys=C.make_model(P.update(P.all_fields(),changes))
    polys[0]+=X.rho**2*X.s**4*X.T2*X.S_(v*v for v in X.gradK)
    return C.flatten(polys)


def screen(entries,fields):
    import design2 as D
    net=C.root_net(entries,F(1,12),F(1,12),22)[:,0].astype(float)
    loc=C.locations(fields)
    pts=[(F(i,28),F(j,28)) for i in range(29) for j in range(i+1)]
    rng=np.random.default_rng(729)
    for _ in range(650):
        i=int(rng.integers(8193)); j=int(rng.integers(i+1))
        pts.append((F(i,8192),F(j,8192)))
    for dx in [-400,-200,-96,-48,-24,-12,-6,-3,0,3,6,12,24,48,96,200,400]:
        for j in [0,1,3,6,12,24,48,96,192]:
            pts.append((F(5793+dx,8192),F(j,8192)))
    powers=np.array(C.inds);multi=np.array([C.multi(p) for p in C.inds])
    out=[]
    for offset in range(0,len(pts),48):
        batch=pts[offset:offset+48]
        y,z=np.array(batch,float).T
        bc=np.column_stack([1-y,(y-z)*4/3,z*8/5]);bc/=bc.sum(1,keepdims=True)
        val=(np.prod(bc[:,None,:]**powers[None,:,:],2)*multi)@net
        for p,a in zip(batch,val):
            t,_=D.witness(a,loc)
            out.append((t,p))
    bad=[(m,p) for m,p in sorted(out) if m< -1e-8]
    print('tested',len(pts),'points; smallest numerical margin',min(out),'negative',len(bad),flush=True)
    return bad


def separator(rows):
    import scipy.linalg as la
    import scipy.sparse as sp
    import clarabel
    f=np.array(rows,float)
    sc=np.max(abs(f),axis=1)
    f=f/np.maximum(sc[:,None],1e-100)
    index={key:i for i,key in enumerate(C.monos)}
    nm=len(index); A=[];rhs=[];cones=[];trace=np.zeros(nm+1)
    for B in C.blocks:
        for j,w in enumerate(B):
            for i,v in enumerate(B[:j+1]):
                m=index[tuple(sorted(v+w))]
                row=np.zeros(nm+1);row[m]=-1. if i==j else -2**.5
                if i==j:row[-1]=1;trace[m]+=1
                A.append(row);rhs.append(0.)
        cones.append(clarabel.PSDTriangleConeT(len(B)))
    # Pairing strictly positive on Theta+GK prevents a PSD representation for -(Theta+GK).
    A.append(np.r_[-f[0],1]);rhs.append(0.);cones.append(clarabel.NonnegativeConeT(1))
    local=f[1:]
    _,r,piv=la.qr(local.T,mode='economic',pivoting=True)
    rank=sum(np.abs(r.diagonal())>1e-10)
    A.extend(np.column_stack([local[piv[:rank]],np.zeros(rank)]))
    rhs.extend([0.]*rank);A.append(trace);rhs.append(1.)
    cones.append(clarabel.ZeroConeT(rank+1))
    q=np.zeros(nm+1);q[-1]=-1
    st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
    st.tol_feas=st.tol_gap_abs=1e-12;st.tol_gap_rel=1e-10
    sol=clarabel.DefaultSolver(sp.csc_matrix((nm+1,nm+1)),q,sp.csc_matrix(A),
                                np.array(rhs),cones,st).solve()
    print('dual proposal',sol.status,sol.x[-1],flush=True)
    if sol.x[-1]<=0:return None
    # Pivot well-scaled columns early. Exact elimination enforces every local equality.
    _,_,order=la.qr(local,mode='economic',pivoting=True)
    mat=fmpq_mat([[r[i] for i in order] for r in rows[1:]])
    red,rk=mat.rref()
    vals=[C.fq(F(round(sol.x[i]*2**53),2**53)) for i in order]
    for i in range(rk):
        j=next(j for j in range(nm) if red[i,j])
        vals[j]=-sum(red[i,k]*vals[k] for k in range(j+1,nm) if red[i,k])
    moments=[None]*nm
    for i,v in zip(order,vals):moments[i]=v
    try:
        C.test_separator(rows,moments)
    except AssertionError:
        return None
    return moments


def main(replay):
    entries,fields=model()
    if replay:
        d=json.loads(ART.read_text())
        assert d['S']=='12/1' and d['c']=='1/1'
        point=tuple(C.rational(v) for v in d['point'])
        assert len(point)==2 and 0<=point[1]<=point[0]<=1
        val=C.test_separator(C.values_at(entries,fields,(*point,F(1,12))),
                      [C.fq(C.rational(x)) for x in d['moments']])
        print('EXACT separator at S=12, point',point,'strictly positive pairing',float(val),flush=True)
        return
    bad=screen(entries,fields)
    for _,point in bad[:6]:
        rows=C.values_at(entries,fields,(*point,F(1,12)))
        w=separator(rows)
        if w is not None:
            ART.write_text(json.dumps(dict(S='12/1',c='1/1',point=list(map(rat,point)),
                 moments=[rat(P.fq(a)) for a in w]),separators=(',',':'))+'\n')
            print('EXACT obstruction for this repaired vector at',point,flush=True)
            return

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--replay',action='store_true')
    main(p.parse_args().replay)
