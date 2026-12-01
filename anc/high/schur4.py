"""Exact second-order test for a neighbourhood of the Cartan spectrum at fixed S=12."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
import check_exact as C
import exactfam as X
import cartan4 as P
from endpoint4 import Quad, echelon

DIRECTIONS=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
ART=Path('cartan4_schur.json')


def setup():
    d=json.loads(P.ART.read_text())
    changes={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in d['corrections']}
    cols=P.update(P.all_fields(),changes)
    w0=[Quad(F(a),F(b)) for a,b in d['witness']]
    polys=C.make_model(cols)
    polys[0]+=X.rho**2*X.s**4*X.T2*X.S_(v**2 for v in X.gradK)
    baseline={};free={}
    for a in DIRECTIONS:
        raw=[P.packed(P.fiber(p,a)) for p in polys]
        local=raw[1:]
        baseline[a]=[-c for c in raw[0]]
        for w,col in zip(w0,local):
            for i,v in enumerate(col):
                if v:baseline[a][i]-=w*v
        free[a]=local
    for k,(a,b) in enumerate(zip(C.ref,C.alt)):
        col=[P.ZERO]*len(baseline[(0,0)])
        col[a]=Quad(int(C.factor[a]));col[b]=Quad(-int(C.factor[b]))
        free[0,0].append(col)
        w=w0[10+k]
        baseline[0,0][a]-=w*col[a];baseline[0,0][b]-=w*col[b]
    return baseline,free


def projections():
    _,jets=P.kernel_rows()
    parts=[]
    for b,B in enumerate(C.blocks):
        z=[jet[b] for jet in jets if any(jet[b])]
        if not z:continue
        _,piv,ids=echelon(z,len(B))
        ss=[[(i,P.ONE)] for i in range(len(B)) if i not in piv]
        kk=[[(i,a) for i,a in enumerate(z[j]) if a] for j in ids]
        def pairs(u,v):
            return [[(int(C.offsets[b])+max(i,j)*(max(i,j)+1)//2+min(i,j),x*y)
                     for i,x in p for j,y in q] for p in u for q in v]
        parts.append((b,len(ss),len(kk),pairs(ss,ss),pairs(ss,kk),pairs(kk,kk)))
    return parts


def difference(a,b):
    return a[0]-b[0],a[1]-b[1]


def equality_projection(guess,base,free,rows):
    lhs=[x for col in free[0,0] for x in P.split(P.action(rows,col),True)]
    sol=[]
    for d,v in zip(DIRECTIONS[1:3],guess):
        rhs=P.split([-a for a in P.action(rows,base[d])],False)
        red=P.constraint_rref(lhs+rhs)
        val=P.assign(red,[q for w in v for q in w])
        sol.append([Quad(*val[i:i+2]) for i in range(0,len(val),2)])
    return sol+guess[2:]


def proposal(base,free,parts,curvature=None):
    import scipy.sparse as sp
    import scipy.linalg as la
    import clarabel
    n=len(free[0,0])
    # One skew parameter for every pair of independent kernel vectors.
    ns=sum(k*(k-1)//2 for _,m,k,*_ in parts)
    N=5*n+ns
    mats={}
    for d in DIRECTIONS:
        A=np.zeros((1+N,len(C.factor)))
        A[0]=list(map(P.real,base[d]))
        for j,h in enumerate(DIRECTIONS[1:]):
            k=difference(d,h)
            if k in free:
                A[1+j*n:1+j*n+len(free[k])]=[[-P.real(x) for x in col] for col in free[k]]
        mats[d]=A
    eq=[];ineq=[];right=[];cones=[];sj=5*n
    for b,m,k,Arows,Brows,Krows in parts:
        def get(d,rows,n1,n2):
            T=np.zeros((len(C.factor),len(rows)))
            for j,r in enumerate(rows):
                for idx,a in r:T[idx,j]+=P.real(a)
            return (mats[d]@T).reshape(-1,n1,n2)
        block=np.zeros((1+N,m+2*k,m+2*k))
        aa=get((0,0),Arows,m,m)[0]
        block[0,:m,:m]=aa
        for i,d in enumerate(DIRECTIONS[1:3]):
            rr=slice(m+i*k,m+(i+1)*k)
            B=get(d,Brows,m,k)
            block[:,:m,rr]=B;block[:,rr,:m]=B.transpose(0,2,1)
            h=get(d,Krows,k,k)
            ix,jx=np.tril_indices(k)
            eq.extend(h[:,ix,jx].T)
        t=slice(m,m+k);s=slice(m+k,m+2*k)
        block[:,t,t]=get((2,0),Krows,k,k)
        block[:,s,s]=get((0,2),Krows,k,k)
        cz=get((1,1),Krows,k,k)/2
        for i in range(k):
            for j in range(i):
                cz[1+sj,i,j]+=1;cz[1+sj,j,i]-=1;sj+=1
        block[:,t,s]=cz;block[:,s,t]=cz.transpose(0,2,1)
        # Diagonal equilibration is a proposal aid; proof uses the exact original basis.
        if curvature is None:
            diag=1/np.sqrt(np.maximum(abs(np.diag(aa)),1e-9))
            fac=np.r_[diag,np.ones(2*k)]
            block*=fac[None,:,None]*fac[None,None,:]
        else:
            W=np.eye(m+2*k);W[:m,:m]=np.linalg.inv(np.linalg.cholesky(aa))
            block=W@block@W.T
        ix,jx=np.tril_indices(m+2*k)
        sv=block[:,ix,jx]*np.where(ix==jx,1.,2**.5)
        ineq.append(-sv[1:].T)
        margins=1e-5 if curvature is None else np.where(ix<m,.01,curvature)
        right.extend(sv[0]-margins*(ix==jx))
        cones.append(clarabel.PSDTriangleConeT(m+2*k))
    assert sj==N
    eq=np.asarray(eq)
    _,r,piv=la.qr(eq[:,1:].T,mode='economic',pivoting=True)
    count=sum(abs(r.diagonal())>1e-9)
    eq=eq[piv[:count]]
    ineq.append(eq[:,1:]);right.extend(-eq[:,0])
    cones.append(clarabel.ZeroConeT(count))
    M=np.vstack(ineq)
    keep=np.max(abs(M),axis=0)>1e-12
    scale=np.max(abs(M[:,keep]),axis=0)
    M=sp.csc_matrix(M[:,keep]/scale)
    dim=M.shape[1]
    st=clarabel.DefaultSettings();st.verbose=False;st.max_threads=1
    st.tol_gap_abs=st.tol_feas=1e-10
    sol=clarabel.DefaultSolver(sp.eye(dim,format='csc'),np.zeros(dim),M,np.array(right),cones,st).solve()
    print('quadratic Schur proposal',str(sol.status),'active variables',dim,flush=True)
    if str(sol.status) not in ('Solved','AlmostSolved'):
        raise ArithmeticError('no reliable quadratic proposal')
    x=np.zeros(N);x[keep]=np.asarray(sol.x)/scale
    y=[Quad(F(round(v*2**42),2**42)) for v in x]
    return [y[i*n:(i+1)*n] for i in range(5)],y[5*n:]


def verify(base,free,parts,ws,skews):
    mats={}
    for d in DIRECTIONS:
        m=base[d][:]
        for h,w in zip(DIRECTIONS[1:],ws,strict=True):
            k=difference(d,h)
            if k not in free:continue
            for v,col in zip(w,free[k]):
                if v:
                    for i,a in enumerate(col):
                        if a:m[i]-=v*a
        mats[d]=m
    skew=iter(skews)
    for b,m,k,ar,br,kr in parts:
        def proj(d,rows,r,c):
            p=P.action(rows,mats[d])
            return [p[i*c:(i+1)*c] for i in range(r)]
        assert not any(P.action(kr,mats[1,0])+P.action(kr,mats[0,1]))
        a=proj((0,0),ar,m,m)
        b1=proj((1,0),br,m,k);b2=proj((0,1),br,m,k)
        xx=proj((2,0),kr,k,k);zz=proj((0,2),kr,k,k)
        cross=[[x/2 for x in row] for row in proj((1,1),kr,k,k)]
        for i in range(k):
            for j in range(i):
                v=next(skew);cross[i][j]+=v;cross[j][i]-=v
        mat=[a[i]+b1[i]+b2[i] for i in range(m)]
        mat += [[row[i] for row in b1]+xx[i]+cross[i] for i in range(k)]
        mat += [[row[i] for row in b2]+[row[i] for row in cross]+zz[i] for i in range(k)]
        prev=P.ONE
        for i in range(len(mat)):
            p=mat[i][i]
            if not P.positive(p):raise ArithmeticError(f'Schur pencil block {b}, minor {i+1} failed')
            for j in range(i+1,len(mat)):
                for l in range(j,len(mat)):
                    mat[j][l]=(p*mat[j][l]-mat[j][i]*mat[i][l])/prev
                    mat[l][j]=mat[j][l]
            prev=p
        print('exact positive quadratic Schur pencil',b,'size',len(mat),flush=True)
    assert next(skew,None) is None


def main(design):
    base,free=setup();parts=projections()
    if design:
        ws,skew=proposal(base,free,parts)
        rows=[r for _,_,_,_,_,kr in parts for r in kr]
        ws=equality_projection(ws,base,free,rows)
    else:
        info=json.loads(ART.read_text())
        decode=lambda arr:[Quad(F(a),F(b)) for a,b in arr]
        ws=[decode(v) for v in info['w']];skew=decode(info['skew'])
    assert len(ws)==5 and all(len(w)==len(free[0,0]) for w in ws)
    verify(base,free,parts,ws,skew)
    if design:
        enc=lambda v:[[str(a),str(b)] for a,b in v]
        ART.write_text(json.dumps(dict(w=[enc(v) for v in ws],skew=enc(skew)),separators=(',',':'))+'\n')
    print('Local second-order condition certified. An explicit outer-cover radius requires a remainder bound.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--design',action='store_true')
    main(p.parse_args().design)
