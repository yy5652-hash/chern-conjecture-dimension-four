"""Repair the right slab vector on the Cartan fibre and test its signed derivative."""
import argparse
import os
import json
from fractions import Fraction as F
from pathlib import Path
from flint import fmpq_mat
import numpy as np
import balanced4
import cartan4 as P
import schur4
import check_exact as C
from endpoint4 import Quad,echelon

SCALE=2**14
SOURCE=Path('coeff_4_R.json')

def seed(path=None):
    return [[C.deep_tuple(k),[[i,j,str(F(x)*SCALE)] for i,j,x in cc]]
            for k,cc in json.loads((path or SOURCE).read_text())]

def artifact(kind):
    prefix=os.environ.get('CHERN6_RIGHT_PREFIX','cartan6_right')
    if not prefix.replace('_','').isalnum():raise ValueError('invalid local artifact prefix')
    return Path(f'{prefix}_{kind}.json')

def select():
    P.ART=artifact('fiber')
    schur4.ART=artifact('schur')
    P.all_fields=seed

def changes_for(cols,path):
    rows=json.loads(path.read_text())
    D=fmpq_mat([[C.fq(x) for x in row[:-1]] for row in rows])
    flat=[C.fq(x) for k,cc in cols for i,j,x in cc]
    v=fmpq_mat(len(flat),1,flat)
    corr=-D.transpose()*(D*D.transpose()).solve(D*v)
    return {(k,i,j):P.fq(corr[n,0]) for n,(k,i,j) in
            enumerate((k,i,j) for k,cc in cols for i,j,x in cc) if corr[n,0]}

def fit():
    # The design cache only proposes corrections. Replay rebuilds the complete
    # polynomial, exact kernel equalities, and complement leading minors.
    path=Path('cache/cartan4_global_constraints.json')
    if not path.exists():
        P.design(balanced=True)
        data=json.loads(P.ART.read_text())
        data.update(seed=SOURCE.name,seed_scale=SCALE)
        P.ART.write_text(json.dumps(data,separators=(',',':'))+'\n')
        return
    # Cartan kernel/spatial-slope constraints on the divergence coefficients
    # are homogeneous. GK has zero value and first derivative on these jets.
    cols=seed()
    change=changes_for(cols,path)
    cols=P.update(cols,change)
    fixed,free=P.fields(cols)
    rr,jets=P.kernel_rows()
    wp=SOURCE.with_suffix('.locals.json')
    if wp.exists():
        w=np.array(json.loads(wp.read_text())[:10+C.K])*SCALE
        assert w.shape==(10+C.K,) and np.isfinite(w).all()
    else:w=P.numeric_witness(fixed,free,jets)
    base=[a for col in free for a in P.split(P.action(rr,col),True)]
    reduced=P.constraint_rref(base+P.split(P.action(rr,fixed),False))
    sol=P.assign(reduced,[q for f in w for q in (F(round(float(f)*2**44),2**44),F(0))])
    w=[Quad(*sol[i:i+2]) for i in range(0,len(sol),2)]
    P.verify(cols,w,jets)
    out=dict(S='12/1',y='sqrt(2)/2',z='0/1',c='1/1',seed=SOURCE.name,seed_scale=SCALE,
             corrections=[[k,i,j,str(v)] for (k,i,j),v in change.items()],
             witness=[[str(a),str(b)] for a,b in w])
    P.ART.write_text(json.dumps(out,separators=(',',':'))+'\n')

def slope(design):
    import slope5
    # The previous sign-specific assertion belongs to the left seed.
    # Independently build the total reciprocal derivative and local freedoms.
    import exactfam as X
    data=json.loads(P.ART.read_text())
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in data['corrections']}
    pol=C.make_model(P.update(seed(),changes))
    pol[0]+=X.rho**2*X.s**4*X.T2*X.S_(v*v for v in X.gradK)
    wt=[Quad(*map(F,x)) for x in data['witness']]
    base=[P.ZERO]*len(C.factor)
    free=[[-v for v in P.packed(P.fiber(p))] for p in pol[1:]]
    for j,(a,b) in enumerate(zip(C.ref,C.alt)):
        col=[P.ZERO]*len(C.factor)
        col[a]=Quad(-int(C.factor[a]));col[b]=Quad(int(C.factor[b]));free.append(col)
    for i,p in enumerate(pol):
        # e=e0-delta, and the target has an overall minus sign.
        deriv=P.packed(P.fiber(p.derivative(2)))
        w=P.ONE if i==0 else wt[i-1]
        base=[a+b*w for a,b in zip(base,deriv)]
    rows=[]
    for _,_,k,_,_,kr in schur4.projections():
        rows.extend(kr[i*k+j] for i in range(k) for j in range(i+1))
    t=P.action(rows,base)
    vs=[P.action(rows,c) for c in free]
    _,_,ids=echelon(vs,len(rows))
    path=artifact('slope')
    if design:
        import scipy.sparse as sp
        import clarabel
        sc=np.array([1.,2**.5,1.,1.,1.])
        d=np.array([[P.real(x) for x in vs[j]] for j in ids]).T
        A=sp.csc_matrix(np.column_stack([-d*sc[:,None],[1,0,1,1,1]]))
        st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
        sol=clarabel.DefaultSolver(sp.csc_matrix((len(ids)+1,len(ids)+1)),np.r_[np.zeros(len(ids)),-1.],A,
                np.array(list(map(P.real,t)))*sc,[clarabel.PSDTriangleConeT(k) for k in (2,1,1)],st).solve()
        change=[(j,F(round(v*2**36),2**36)) for j,v in zip(ids,sol.x)]
        print('right derivative proposal',sol.status,sol.x[-1],flush=True)
        slope5.verify(t,vs,1,change)
        path.write_text(json.dumps([[int(j),str(q)] for j,q in change])+'\n')
    ch=[(j,F(q)) for j,q in json.loads(path.read_text())]
    mins=slope5.verify(t,vs,1,ch)
    print('EXACT right kernel derivative: positive leading minors',[str(x) for x in mins],flush=True)

def schur_fit():
    base,free=schur4.setup()
    scaled={k:[v/SCALE for v in vs] for k,vs in base.items()}
    parts=schur4.projections()
    rows=[r for _,_,_,_,_,kr in parts for r in kr]
    wp=SOURCE.with_suffix('.locals.json')
    saved=json.loads(wp.read_text()) if wp.exists() else []
    nf=10+C.K
    proposed=False
    if len(saved)==6*nf+1:
        w=[ [Quad(F(round(v*2**42),2**42)) for v in saved[j*nf:(j+1)*nf]] for j in range(1,6)]
        w=schur4.equality_projection(w,scaled,free,rows)
        # Convert the single skew entry from the orthonormal kernel frame
        # of the design to the two original jet columns of the exact checker.
        jets=P.kernel_rows()[1]
        Z=np.array([[P.real(a) for a in jet[0]] for jet in jets]).T
        U,_,_=np.linalg.svd(Z,full_matrices=True)
        nonzero=[jet[0] for jet in jets if any(jet[0])]
        _,_,ids=echelon(nonzero,len(C.blocks[0]))
        W=np.array([[P.real(a) for a in nonzero[j]] for j in ids]).T
        v=saved[-1]*np.linalg.det(U[:,:2].T@W)
        for sign in (-1,1):
            skew=[Quad(F(round(sign*v*2**42),2**42))]
            try:
                schur4.verify(scaled,free,parts,w,skew)
                ws=w;proposed=True;break
            except ArithmeticError:pass
    for curvature in (() if proposed else (.005,None,.00005)):
        try:
            ws,skew=schur4.proposal(scaled,free,parts,curvature)
            ws=schur4.equality_projection(ws,scaled,free,rows)
            schur4.verify(scaled,free,parts,ws,skew)
            break
        except ArithmeticError as exc:
            print('rejected Schur proposal',curvature,exc,flush=True)
    else:
        if not proposed:raise ArithmeticError('right Schur fit failed')
    enc=lambda v:[[str(a*SCALE),str(b*SCALE)] for a,b in v]
    schur4.ART.write_text(json.dumps(dict(w=[enc(v) for v in ws],skew=enc(skew)),separators=(',',':'))+'\n')

if __name__=='__main__':
    select()
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['fit','fiber','schur-fit','schur','slope-fit','slope'])
    p.add_argument('--seed',type=Path,default=SOURCE)
    args=p.parse_args()
    SOURCE=args.seed
    step=args.step
    if step!='fit':
        saved=json.loads(P.ART.read_text())
        assert saved['seed_scale']==SCALE
        SOURCE=Path(saved['seed'])
    if step=='fit':fit()
    elif step=='fiber':P.replay()
    elif step=='schur-fit':schur_fit()
    elif step=='schur':schur4.main(False)
    else:slope(step=='slope-fit')
