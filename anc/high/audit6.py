"""Independent rational evaluation of the extended prism product."""
from fractions import Fraction as F
from math import comb
import numpy as np
import check_exact as C
import transfer6 as T

def basis(bary,degree):
    return [C.multi(ix)*bary[0]**ix[0]*bary[1]**ix[1]*bary[2]**ix[2]
            for i in range(degree+1) for j in range(degree-i+1)
            for ix in [(i,j,degree-i-j)]]

def time_basis(t,n):
    return [comb(n,j)*t**j*(1-t)**(n-j) for j in range(n+1)]

def main():
    rng=np.random.default_rng(226113)
    net=rng.integers(-2**32,2**32,(len(C.inds),3,22),dtype=np.int64)
    loc=[(np.array([i]),np.array([0 if i==21 else i%7])) for i in range(22)]
    ws=rng.integers(-3*T.Q,3*T.Q,(3,2,10+C.K),dtype=np.int64)
    w0=rng.integers(-T.Q,T.Q,(3,10),dtype=np.int64)
    controls,error=T.matrices(net,loc,w0,ws,0)
    for bc,t in [((F(1,6),F(1,3),F(1,2)),F(3,7)),((F(1),F(0),F(0)),F(0))]:
        ww=[sum(b*(t*int(wb[1,j])+(1-t)*int(wb[0,j])) for b,wb in zip(bc,ws))/T.Q
            for j in range(10+C.K)]
        u=[sum(b*int(w[j]) for b,w in zip(bc,w0))/T.Q for j in range(10)]
        bw=basis(bc,C.D);ew=time_basis(t,2)
        values=[sum(a*b*int(net[i,k,j]) for k,b in enumerate(ew) for i,a in enumerate(bw) if a and b)
                for j in range(22)]
        m=C.gram_poly(np.array(ww[10:],object))*values[-1]
        for j,weight in enumerate([1]+ww[:10]+u):
            m[C.first[j%7]]+=weight*values[j]
        m*=-C.factor
        weights=[a*b for a in basis(bc,C.D+1) for b in time_basis(t,3)]
        ids=set(map(int,C.first[:7]))|set(map(int,C.ref[::17]))|set(map(int,C.alt[::17]))
        assert all(abs(m[j]-sum(a*int(x) for a,x in zip(weights,controls[:,j]) if a))<=error for j in ids)
    print('EXACT rational product audit passed at an interior point and a corner, including both multiplier families.')

if __name__=='__main__':main()
