"""Quantify the additional gradient-f3 penalty using the saved endpoint witnesses."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import json
import sector5 as S
import cover5 as V
import far4 as E
import away4
import numpy as np
import exactfam as X

C=S.C

def support(projected):
    from endpoint4 import echelon
    _,jets=S.P.kernel_rows()
    indices=[]
    for b,B in enumerate(C.blocks):
        keep=[len(m)==2 and any(4<=i<12 for i in m) for m in B]
        for jet in jets:assert not any(v for v,k in zip(jet[b],keep) if k)
        if projected:
            _,pivot,_=echelon([jet[b] for jet in jets if any(jet[b])],len(B))
            keep=[keep[i] for i in range(len(B)) if i not in pivot]+[False]*len(pivot)
        indices.extend(int(C.offsets[b])+i*(i+1)//2+i for i,v in enumerate(keep) if v)
    return indices


def identities():
    y,z=X.y,X.z
    assert X.s==4*(1+y*y+z*z)
    for k in range(4):
        assert X.gradf[k]==24*(z*(1-y*y)*X.w[k][0]+y*(1-z*z)*X.w[k][1])
    for a in range(2):
        for b in range(2):
            assert X.S_(X.E[a][i]*X.E[b][i] for i in range(4))==4*(int(a==b)+(y,z)[a]*(y,z)[b])
    # On the local half square, y<=3/4+WIDTH since sqrt(2)<3/2.
    assert (4*(1+(F(3,4)+S.WIDTH)**2+S.WIDTH**2)/6)**11<2
    print('Verified the gradient, repeated-coordinate and local normalization identities.',flush=True)


class Penalty:
    def __init__(self):
        self.c=F(1,1000)

    def check(self,mat,error,weight,indices,lift=False):
        # weight already includes the doubled-Gram SOS majorant and the
        # scale from physical chart units into this leaf's integer units.
        last=None
        while True:
            debit=ceil(weight*self.c)
            if debit==last:
                # A successfully checked integer block after the error debit has
                # determinant >=1 and spectral radius < 19*2^63 < 2^68.
                # Its least eigenvalue exceeds 2^(-68*18) for n<=19.
                ok=C.lift(mat,error,spatial=True) if lift else C.positive(mat,error)
                if not ok:raise ArithmeticError('unpenalized controls failed')
                self.c=min(self.c,F(1,2**1225)/weight)
                print('integer determinant margin gives coefficient',self.c,flush=True)
                return True
            last=debit
            if C.magnitude(mat)+debit+19*error < C.INTMAX//2:
                a=mat.copy();a[:,indices]-=debit
                passed=C.lift(a,error,spatial=True) if lift else C.positive(a,error)
                if passed:return True
            self.c/=10
            print('reduced common G3 coefficient to',self.c,flush=True)


def exterior(penalty):
    S.balanced4.select()
    d=json.loads(Path('cartan4_exterior_4096.json').read_text())
    assert d['S']=='12/1' and F(d['radius'])==S.WIDTH and d['precision']==E.PREC and d['guard']==E.GUARD
    entries,fields=away4.model();loc=C.locations(fields)
    net=tuple(x[:,0].copy() for x in C.root_net(entries,F(1,12),F(1,12),E.PREC,E.GUARD))
    saved={}
    quant=2**40
    for key,vals in d['w'].items():
        p=tuple(C.rational(v) for v in key.split(','))
        ws=[C.rational(x)*quant for x in vals]
        assert len(ws)==10+C.K and all(x.denominator==1 and abs(x)<=2**17*quant for x in ws)
        saved[p]=np.array(list(map(int,ws)),dtype=np.int64)
    used=set();indices=support(False)
    def visit(node,net,vs,err):
        if type(node) is int:
            if node==0:
                assert all(E.inside(E.physical(v),S.WIDTH) for v in vs)
                return 0,1
            assert node in (1,2,3,4)
            used.update(vs)
            control=E.wide_matrices if node>=3 else E.matrices
            a,b,scale=control(net,loc,[saved[v] for v in vs],err,quant,with_scale=True)
            # Every exact control of the H field lies below this rational bound,
            # which propagates to all points by Bernstein convexity.
            col=loc[11][0]
            assert len(col)==1
            hi,lo=net
            values=hi[:,col].astype(object)*(1<<E.GUARD)+lo[:,col].astype(object)
            upper=F(int(values.max())+err,1<<(E.PREC+E.GUARD))
            assert upper>0
            penalty.check(a,b,1152*upper*scale,indices,lift=node in (2,4))
            return 1,0
        assert len(node)==3 and type(node[0]) is int and node[0] in range(3)
        axis=node[0]
        out=[visit(node[i+1],n,v,err+C.D) for i,(n,v) in enumerate(zip(E.subdivide(net,axis),C.children(vs,axis)))]
        return tuple(map(sum,zip(*out)))
    counts=visit(d['tree'],net,C.verts0,1)
    assert set(saved)==used and counts==(2944,11)
    print('EXACT exterior with additional G3 term',counts,'coefficient',penalty.c,flush=True)


def main():
    V.check_basis()
    identities()
    pen=Penalty()
    exterior(pen)
    indices=support(True)
    cols=S.source()
    for i in range(4):
        V.run(S.coefficients(cols,i),i,False,control_test=lambda a,b,scale:pen.check(a,b,2304*scale,indices))
    print('EXACT whole chamber: original global vector, GK coefficient 1, G3 coefficient',pen.c,flush=True)
    print('Equal coefficients for G3+GK:',pen.c,flush=True)

if __name__=='__main__':main()
