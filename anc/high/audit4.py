"""Independent rational evaluations of new exact-cover primitives."""
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import numpy as np
import check_exact as C
import far4
import near4 as N


def tri_weights(bc,d):
    return [C.multi(p)*bc[0]**p[0]*bc[1]**p[1]*bc[2]**p[2]
            for p in [(i,j,d-i-j) for i in range(d+1) for j in range(d+1-i)]]


def rect_weights(k,u):
    return [comb(k,i)*u**i*(1-u)**(k-i) for i in range(k+1)]


def check_refined_holes():
    data=json.loads(Path('cartan4_exterior_4096.json').read_text())
    radius=F(2011,8388608)
    holes=[]
    def visit(node,vertices,depth):
        if isinstance(node,list):
            for child,vs in zip(node[1:],C.children(vertices,node[0]),strict=True):
                visit(child,vs,depth+1)
        elif node==0:
            assert all(far4.inside(far4.physical(v),radius) for v in vertices)
            holes.append(F(1,2**depth))
    visit(data['tree'],C.verts0,0)
    assert len(holes)==11 and sum(holes)==F(105,2**29)
    print('Refined exterior: all 11 skipped triangles strictly inside half-width',radius,
          'relative reference-triangle area',sum(holes))


def check():
    rng=np.random.default_rng(7123)
    n=rng.integers(-2**48,2**48,(20,15),dtype=np.int64)
    p=rng.integers(-2**38,2**38,(1,15),dtype=np.int64)
    for quant in (far4.WQ,2**40):
        assert np.array_equal(far4.product(n,p,quant),n.astype(object)*p.astype(object)//quant)
    h=rng.integers(-2**37,2**37,(len(C.inds),3),dtype=np.int64)
    lo=rng.integers(0,2**far4.GUARD,h.shape,dtype=np.int64)
    full=h.astype(object)*2**far4.GUARD+lo.astype(object)
    for axis in range(3):
        for (hi,ll),ref in zip(far4.subdivide((h,lo),axis),C.child_nets(full,axis)):
            assert np.array_equal(hi.astype(object)*2**far4.GUARD+ll.astype(object),ref)
    # In each design create independent baseline, local and Gram columns, then evaluate
    # the pointwise expression and the computed product controls at a rational point.
    fields=np.array([(j,j) for j in range(12)])
    loc=C.locations(fields)
    hi=rng.integers(-10**7,10**7,(len(C.inds),12),dtype=np.int64)
    lo=rng.integers(0,2**far4.GUARD,hi.shape,dtype=np.int64)
    w=rng.integers(-3*far4.WQ,3*far4.WQ,(3,10+C.K),dtype=np.int64)
    a,b=far4.matrices((hi,lo),loc,w,0)
    scale=1+max(sum(abs(int(x)) for x in ww)//far4.WQ for ww in w)
    shift=max(0,min(far4.GUARD,58-((C.magnitude(hi)+1)*(scale+4)).bit_length()))
    bc=(F(2,7),F(1,7),F(4,7))
    tw=tri_weights(bc,C.D)
    val=[sum(u*F(int(i)*2**far4.GUARD+int(j),2**(far4.GUARD-shift))
             for u,i,j in zip(tw,hi[:,c],lo[:,c])) for c in range(12)]
    ww=[sum(t*F(int(x),far4.WQ) for t,x in zip(bc,col)) for col in w.T]
    out=C.gram_poly(np.array(ww[10:],object))*val[-1]
    out[C.first[0]]+=val[0]
    for j in range(1,11):out[C.first[j]]+=val[j]*ww[j-1]
    out=-out*C.factor
    tw=tri_weights(bc,C.D+1)
    for j in set(C.first[:11])|set(C.ref[:5])|set(C.alt[-5:]):
        assert abs(out[j]-sum(t*int(x) for t,x in zip(tw,a[:,j])))<=b
    # A constant polynomial has identical controls, even after multiplication
    # and degree elevation. Compute those controls with unbounded integers.
    quant=2**40
    const_hi=np.broadcast_to(hi[0],hi.shape)
    const_lo=np.broadcast_to(lo[0],lo.shape)
    controls,bound=far4.wide_matrices((const_hi,const_lo),loc,[w[0]]*3,0,quant)
    field=hi[0].astype(object)*2**far4.GUARD+lo[0]
    ref=C.gram_poly(w[0,10:].astype(object))*field[-1]
    ref[C.first[0]]+=field[0]*quant
    for j in range(1,11):
        ref[C.first[j]]+=field[j]*int(w[0,j-1])
    ref*=-(C.D+1)*C.factor
    shift=max(0,max(abs(int(x)) for x in ref).bit_length()-56)
    assert bound==1 and np.all(controls==(ref>>shift))
    rngnet=rng.integers(-2**24,2**24,(N.DT+1,N.DU+1,6),dtype=np.int64)
    parts=[(slice(0,2),np.array([1,7])),(slice(2,4),np.array([3,7])),(slice(4,6),np.array([1,3]))]
    ws=rng.integers(-3*N.WQ,3*N.WQ,(4,2),dtype=np.int64)
    controls,bound=N.matrices(rngnet,parts,ws,0)
    t,u=F(3,8),F(2,5)
    xw=rect_weights(N.DT,t);yw=rect_weights(N.DU,u)
    val=[sum(x*y*int(rngnet[i,j,k]) for i,x in enumerate(xw) for j,y in enumerate(yw)) for k in range(6)]
    weight=[sum(x*y*F(int(ws[2*i+j,k]),N.WQ) for i,x in enumerate((1-t,t)) for j,y in enumerate((1-u,u))) for k in range(2)]
    xw=rect_weights(N.DT+1,t);yw=rect_weights(N.DU+1,u)
    c=controls.reshape(len(xw),len(yw),-1)
    for j,ref in [(1,val[0]+weight[1]*val[4]),(3,weight[0]*val[2]+weight[1]*val[5]),(7,val[1]+weight[0]*val[3])]:
        z=sum(x*y*int(c[i,l,j]) for i,x in enumerate(xw) for l,y in enumerate(yw))
        assert abs(z-ref)<=bound
    print('Exact comparisons passed: signed 32- and 40-bit dyadic products, all three two-limb splits, triangular and rectangular multiplier products, and wide integer controls.')


if __name__=='__main__':
    check()
    check_refined_holes()
