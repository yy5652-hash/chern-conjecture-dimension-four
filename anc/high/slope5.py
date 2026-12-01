"""Exact one-sided reciprocal-S derivative on the three Cartan kernels."""
from fractions import Fraction as F
import json
from pathlib import Path
import sector5 as S
import schur4
import numpy as np
from endpoint4 import Quad,echelon
P,C,R=S.P,S.C,S.R

def directions():
    import exactfam as X
    S.balanced4.select()
    info=json.loads(P.ART.read_text())
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in info['corrections']}
    polys=C.make_model(P.update(P.all_fields(),changes))
    polys[0]+=X.rho**2*X.s**4*X.T2*X.S_(v*v for v in X.gradK)
    entries,fields=C.flatten(polys)
    # Fix the positive normalization H at its S=12 centre value.
    # Gram-kernel coefficients can be continued in these fixed units.
    baseline=[P.ZERO]*len(C.factor)
    free=[[P.ZERO]*len(C.factor) for _ in range(10+C.K)]
    w=[Quad(F(a),F(b)) for a,b in info['witness']]
    for d,(f,m) in zip(entries,fields):
        if f==11:continue
        k=C.first[m]
        val=der=P.ZERO
        for (p,z,j),v in d.items():
            if z:continue
            p,j=int(p),int(j)
            a=-P.fq(v)*int(C.factor[k])/(P.H*2**((p+1)//2)*12**j)
            q=Quad(0,a) if p%2 else Quad(a)
            val+=q;der+=q*(12*j)
        if f:free[f-1][k]=val
        baseline[k]+=der*(w[f-1] if f else P.ONE)
    for j,(a,b) in enumerate(zip(C.ref,C.alt)):
        free[10+j][a]=Quad(-int(C.factor[a]))
        free[10+j][b]=Quad(int(C.factor[b]))
    # Evaluation on either genuine Cartan jet is a PSD functional on the
    # kernel blocks. Every local or Gram multiplier slope disappears there.
    for jet in P.kernel_rows()[1]:
        row=[]
        for offset,part in zip(C.offsets,jet):
            for i,v in enumerate(part):
                for k,u in enumerate(part[:i+1]):
                    if v and u:row.append((int(offset)+i*(i+1)//2+k,v*u*(1 if i==k else 2)))
        assert all(not P.action([row],col)[0] for col in free)
        value=P.action([row],baseline)[0]
        assert P.positive(value)
        print('EXACT Cartan evaluation of positive-e derivative',str(value),flush=True)
    sizes=[];rows=[]
    for _,_,k,_,_,kr in schur4.projections():
        sizes.append(k)
        rows.extend(kr[i*k+j] for i in range(k) for j in range(i+1))
    assert sizes==[2,1,1]
    target=P.action(rows,baseline)
    vecs=[P.action(rows,col) for col in free]
    _,_,ids=echelon(vecs,len(rows))
    assert len(ids)==3
    return target,vecs,ids

def verify(t,vs,sgn,change):
    a=[sgn*x for x in t]
    for j,q in change:
        assert 0<=j<len(vs)
        a=[x+q*y for x,y in zip(a,vs[j])]
    minors=[a[0],a[0]*a[2]-a[1]**2,a[3],a[4]]
    assert all(P.positive(v) for v in minors)
    return minors

def main(design):
    t,vs,ids=directions()
    path=Path('cartan5_slope.json')
    if design:
        import clarabel
        import scipy.sparse as sp
        sig=np.array([1.,2**.5,1.,1.,1.])
        dirs=np.array([[P.real(x) for x in vs[j]] for j in ids]).T
        mat=sp.csc_matrix(np.column_stack([-dirs*sig[:,None],[1,0,1,1,1]]))
        rhs=np.array([P.real(x) for x in t])*sig
        st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
        saved=[]
        for sgn in (1,-1):
            sol=clarabel.DefaultSolver(sp.csc_matrix((4,4)),np.array([0.,0.,0.,-1.]),mat,sgn*rhs,
                [clarabel.PSDTriangleConeT(k) for k in (2,1,1)],st).solve()
            print('proposed signed reciprocal-S slope',sgn,sol.status,sol.x[-1],flush=True)
            change=[(int(j),F(round(float(w)*2**40),2**40)) for j,w in zip(ids,sol.x)]
            try:mins=verify(t,vs,sgn,change)
            except AssertionError:continue
            saved.append([sgn,[[j,str(q)] for j,q in change]])
        path.write_text(json.dumps(saved)+'\n')
    saved=json.loads(path.read_text())
    assert [row[0] for row in saved]==[1]
    for sign,chg in saved:
        assert sign in (-1,1)
        mins=verify(t,vs,sign,[(j,F(q)) for j,q in chg])
        print('EXACT positive projected reciprocal-S derivative, sign',sign,'Q(sqrt(2)) leading minors',
              [str(q) for q in mins],flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--design',action='store_true')
    main(p.parse_args().design)
