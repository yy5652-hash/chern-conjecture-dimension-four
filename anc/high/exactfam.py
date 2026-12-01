"""Exact polynomial builder (checker A). Scaling: lambda=(1+y+z,1-y-z,-1+y-z,-1-y+z), s=|lambda|^2, ambient curvature kappa=e*s, e=1/S.
On M: |T|^2=rho:=s^2(1-4e). '1' is replaced by sigma=|T|^2/rho; V is replaced by Vs=rho*V; every family is multiplied by rho^2.
Variables: y,z,e, t0..t3 (T_ijk with l missing), w{d}{a}: h_iid=sum_a E[a][i] w_da, u0..u15 (kernel part of rho*V)."""
import itertools as it, pickle, os, sys, time
from flint import fmpq_mpoly_ctx, fmpq, Ordering
names=['y','z','e']+['t%d'%l for l in range(4)]+['w%d%d'%(d,a) for d in range(4) for a in range(2)]+['u%d'%i for i in range(16)]
ctx=fmpq_mpoly_ctx.get(tuple(names),Ordering.lex);G=ctx.gens();y,z,e=G[:3];t=G[3:7];w=[[G[7+2*d+a] for a in range(2)] for d in range(4)];u=G[15:31]
ONE=ctx.constant(fmpq(1));ZERO=ctx.constant(fmpq(0));Q=lambda a,b=1:fmpq(a,b)
R4=range(4)
lam=[1+y+z,1-y-z,-1+y-z,-1-y+z];lam=[ONE*l for l in lam]
H1,H2,H3=(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)
E=[[H2[i]-y*H1[i] for i in R4],[H3[i]-z*H1[i] for i in R4]]
def S_(g):
    r=ZERO
    for a in g: r=r+a
    return r
s=S_(l*l for l in lam);kap=e*s;rho=s**2*(1-4*e)
assert S_(lam)==0 and all(S_(E[a])==0 and S_(E[a][i]*lam[i] for i in R4)==0 for a in (0,1))
lp=[[ONE]*4,lam,[l**2 for l in lam],[l**3 for l in lam]]
T={}
for i,j,k in it.combinations_with_replacement(R4,3):
    if len({i,j,k})==3: v=t[6-i-j-k]
    else:
        c=[a for a in {i,j,k} if (i,j,k).count(a)>=2][0]; rest=list((i,j,k));rest.remove(c);rest.remove(c);d=rest[0]
        v=S_(E[a][c]*w[d][a] for a in (0,1))
    for p in set(it.permutations((i,j,k))):T[p]=v
T2=S_(T[i,j,k]**2 for i in R4 for j in R4 for k in R4)
Qm=[[S_(T[i,j,k]*T[i,j,l] for i in R4 for j in R4) if k<=l else None for l in R4] for k in R4]
Qm=[[Qm[min(k,l)][max(k,l)] for l in R4] for k in R4]
for k in R4:
    assert S_(T[i,i,k] for i in R4)==0 and S_(lam[i]*T[i,i,k] for i in R4)==0
d=lambda a,b:1 if a==b else 0
Rm={}
for i,j,k,l in it.product(R4,repeat=4):
    v=kap*(d(i,k)*d(j,l)-d(i,l)*d(j,k))+lam[i]*lam[j]*(d(i,k)*d(j,l)-d(i,l)*d(j,k))
    if v!=0:Rm[i,j,k,l]=v
R_=lambda *a:Rm.get(a,ZERO)
# commutator C_ijkl=h_ijkl-h_ijlk=h_im R_mjkl+h_mj R_mikl
C={}
for i,j,k,l in it.product(R4,repeat=4):
    v=lam[i]*R_(i,j,k,l)+lam[j]*R_(j,i,k,l)
    if v!=0:C[i,j,k,l]=v
C_=lambda *a:C.get(a,ZERO)
W={}
for i,j,k,l in it.product(R4,repeat=4):
    v=(C_(i,j,k,l)+C_(i,k,j,l)+C_(k,j,i,l))*Q(1,4)
    if v!=0:W[i,j,k,l]=v
W_=lambda *a:W.get(a,ZERO)
# U: kernel part + particular part, times rho
Us={}
def setsym(idx,v):
    for p in set(it.permutations(idx)):Us[p]=v
n=3
for k,l in it.combinations(R4,2):
    for i in R4:   # U_iikl = lam_i*(-Q_kl)/s ; times rho=s^2(1-4e)
        setsym((i,i,k,l),-lam[i]*Qm[k][l]*s*(1-4*e)+S_(E[a][i]*u[n+a] for a in (0,1)))
    n+=2
assert n==15
setsym((0,1,2,3),u[15])
# diagonal: s_ik=U_iikk. Particular solution, with q_k=Q_kk:
#  -(q lam^T+lam q^T)/s + lam lam^T (q.lam)/s^2 + sigma[-(lam lam2^T+lam2 lam^T)/2 + s diag(lam) - (kappa/2)(1 lam^T+lam 1^T)] ; times rho
q_=[Qm[k][k] for k in R4];ql=S_(q_[k]*lam[k] for k in R4);f=1-4*e
Bq=[(0,0),(0,1),(1,1)]
for i in R4:
    for k in range(i,4):
        v=-(q_[i]*lam[k]+lam[i]*q_[k])*s*f+lam[i]*lam[k]*ql*f
        v=v+T2*(-Q(1,2)*(lam[i]*lp[2][k]+lp[2][i]*lam[k])+(s*lam[i] if i==k else 0)-Q(1,2)*kap*(lam[i]+lam[k]))
        for a,(b,c) in enumerate(Bq): v=v+Q(1,2)*(E[b][i]*E[c][k]+E[c][i]*E[b][k])*u[a]
        setsym((i,i,k,k),v)
Vs={}
for ix in it.product(R4,repeat=4):
    v=Us.get(ix,ZERO)+T2*W_(*ix)
    if v!=0:Vs[ix]=v
V_=lambda *a:Vs.get(a,ZERO)
def selfcheck():
    for k,l in it.product(R4,repeat=2):
        assert S_(V_(i,i,k,l) for i in R4)==0
        assert S_(lam[i]*V_(i,i,k,l) for i in R4)+rho*Qm[k][l]==0
    for i,j,k,l in it.product(R4,repeat=4):
        assert V_(i,j,k,l)-V_(i,j,l,k)==T2*C_(i,j,k,l) and V_(i,j,k,l)==V_(j,i,k,l)==V_(k,j,i,l)
    return True
if __name__=='__main__': print('self-check of trace, |A|^2 and Ricci constraints on Vs (exact):',selfcheck(),{k:len(v) for k,v in list(Vs.items())[:5]})
# ---------------- dual numbers: value and rho*(derivative in direction l)
class Dual:
    __slots__=('v','d')
    def __init__(s,v,d): s.v=v;s.d=d
    def __add__(a,b): return Dual(a.v+b.v,a.d+b.d)
    def __mul__(a,b): return Dual(a.v*b.v,(a.v*b.d if a.v!=0 and b.d!=0 else ZERO)+(a.d*b.v if a.d!=0 and b.v!=0 else ZERO))
def dsum(g):
    v=ZERO;dd=ZERO
    for a in g:
        if a is not None: v=v+a.v;dd=dd+a.d
    return Dual(v,dd)
T_=lambda i,j,k:T[i,j,k]
# gradient of f3 and K at the value level: f3_l=3 sum lam_i^2 h_iil ; K_l=-sum lam_i^3 h_iil  (K=s^2/8-tr A^4/4 with s constant)
gradf=[S_(3*lp[2][i]*T[i,i,l] for i in R4) for l in R4];gradK=[-S_(lp[3][i]*T[i,i,l] for i in R4) for l in R4]
f3=S_(lp[3]);Kd=lam[0]*lam[1]*lam[2]*lam[3]
class Dir:
    """all basic dual objects for direction l"""
    def __init__(o,l):
        o.l=l;o.c={}
        o.Ad=[[[Dual(ONE if i==j else ZERO,ZERO) for j in R4] for i in R4]]
        A1=[[Dual(lam[i] if i==j else ZERO,rho*T[i,j,l]) for j in R4] for i in R4];o.Ad.append(A1)
        for p in(2,3): o.Ad.append([[dsum(o.Ad[p-1][i][m]*A1[m][j] for m in R4) for j in R4] for i in R4])
        o.T={ix:Dual(T[ix],V_(*ix,l)) for ix in it.combinations_with_replacement(R4,3)}
        for ix in list(o.T):
            for p in it.permutations(ix):o.T[p]=o.T[ix]
        o.df=[Dual(Q(3)*a.v,Q(3)*a.d) for a in [dsum(o.Ad[2][i][j]*o.T[i,j,k] for i in R4 for j in R4) for k in R4]]
        o.dK=[Dual(-a.v,-a.d) for a in [dsum(o.Ad[3][i][j]*o.T[i,j,k] for i in R4 for j in R4) for k in R4]]
        for k in R4: assert o.df[k].v==gradf[k] and o.dK[k].v==gradK[k]
    def w(o,ff,q):
        key=('w',ff,q)
        if key not in o.c:
            g=o.df if ff=='f' else o.dK
            o.c[key]=g if q==0 else [dsum(o.Ad[q][i][j]*g[j] for j in R4) for i in R4]
        return o.c[key]
    def dec(o,a,b,c):
        key=('d',a,b,c)
        if key not in o.c:
            X=o.T
            for ax,p in enumerate((a,b,c)):
                if p:
                    Y={}
                    for ix in it.product(R4,repeat=3):
                        Y[ix]=dsum(o.Ad[p][ix[ax]][m]*X[ix[:ax]+(m,)+ix[ax+1:]] for m in R4)
                    X=Y
            o.c[key]=X
        return o.c[key]
    def Phi(o,key):
        k=('Phi',)+key
        if k in o.c:return o.c[k]
        X={}
        if key[0]=='T':
            ps=sorted(set(it.permutations(key[1:])));D=[o.dec(*q) for q in ps];n=fmpq(1,len(ps))
            for ix in it.combinations_with_replacement(R4,3):
                a=dsum(q[ix] for q in D);a=Dual(a.v*n,a.d*n)
                for p in set(it.permutations(ix)):X[p]=a
        else:
            _,p,ff,q=key;ww=o.w(ff,q);A=o.Ad[p]
            for ix in it.combinations_with_replacement(R4,3):
                i,j,k_=ix;a=dsum([A[i][j]*ww[k_],A[i][k_]*ww[j],A[k_][j]*ww[i]]);a=Dual(a.v*fmpq(1,3),a.d*fmpq(1,3))
                for pp in set(it.permutations(ix)):X[pp]=a
        o.c[k]=X;return X
    def cub(o,key,l):
        """component l of the cubic field (as a Dual differentiated in direction o.l)"""
        tt=key[0]
        if tt in('al','ep'):
            if ('sc',key) not in o.c:
                if tt=='al': P=o.Phi(('T',)+key[3]);o.c['sc',key]=dsum(o.T[ix]*P[ix] for ix in it.product(R4,repeat=3))
                else: a,b=o.w(key[3],0),o.w(key[4],key[5]);o.c['sc',key]=dsum(a[i]*b[i] for i in R4)
            return o.w(key[1],key[2])[l]*o.c['sc',key]
        if tt=='be':
            _,a,ff,b,g,c=key;W1=o.w(ff,b);W2=o.w(g,c)
            if ('be',key) not in o.c: o.c['be',key]=[dsum(o.T[m,i,j]*(W1[i]*W2[j]) for i in R4 for j in R4) for m in R4]
            X=o.c['be',key];return X[l] if a==0 else dsum(o.Ad[a][l][m]*X[m] for m in R4)
        if tt=='ga':
            _,a,b,c,dd,ee=key
            if ('q',b,c,dd,ee) not in o.c:
                D1=o.dec(b,dd,ee);D2=o.dec(c,0,0);o.c['q',b,c,dd,ee]=[[dsum(D1[i,m,n]*D2[j,m,n] for m in R4 for n in R4) for j in R4] for i in R4]
            q=o.c['q',b,c,dd,ee];D=o.dec(a,0,0);return dsum(D[l,i,j]*q[i][j] for i in R4 for j in R4)
        if tt=='de':
            _,a,b,c,ff,dd=key;ww=o.w(ff,dd)
            if ('r',ff,dd,b,c) not in o.c:
                D=o.dec(b,c,0);o.c['r',ff,dd,b,c]=[[dsum(D[i,j,k]*ww[k] for k in R4) for j in R4] for i in R4]
            q=o.c['r',ff,dd,b,c];D=o.dec(a,0,0);return dsum(D[l,i,j]*q[i][j] for i in R4 for j in R4)
DIR=None
def dirs():
    global DIR
    if DIR is None: DIR=[Dir(l) for l in R4]
    return DIR
# curvature derivatives (linear in T, unscaled)
def build_lin():
    dR={}
    for i,j,k,l,m in it.product(R4,repeat=5):
        v=ZERO
        if j==l:v=v+T[i,k,m]*lam[j]
        if i==k:v=v+lam[i]*T[j,l,m]
        if j==k:v=v-T[i,l,m]*lam[j]
        if i==l:v=v-lam[i]*T[j,k,m]
        dR[i,j,k,l,m]=v
    dC={}
    for i,j,k,l,m in it.product(R4,repeat=5):
        v=lam[i]*dR[i,j,k,l,m]+lam[j]*dR[j,i,k,l,m]
        for a in R4:
            r=Rm.get((a,j,k,l));
            if r is not None:v=v+T[i,a,m]*r
            r=Rm.get((a,i,k,l))
            if r is not None:v=v+T[a,j,m]*r
        dC[i,j,k,l,m]=v
    R3={}
    for a,b,c,k,m in it.product(R4,repeat=5):
        v=ZERO
        for x in R4:
            if (x,a,k,m) in Rm:v=v+T[x,b,c]*Rm[x,a,k,m]
            if (x,b,k,m) in Rm:v=v+T[a,x,c]*Rm[x,b,k,m]
            if (x,c,k,m) in Rm:v=v+T[a,b,x]*Rm[x,c,k,m]
        R3[a,b,c,k,m]=v
    L={};P={}
    for i,j,k in it.product(R4,repeat=3):
        L[i,j,k]=S_(dC[i,j,k,l,l]+R3[i,j,l,k,l] for l in R4)+(4*kap-s)*T[i,j,k]
        P[i,j,k]=S_(lam[a]*(dC[i,j,k,a,a]+R3[a,i,j,k,a]+dC[a,i,j,a,k]) for a in R4)
    return dC,R3,L,P
dC,R3,Llin,Plin=build_lin()
# rho^2*(quadratic part of P_ijk) = -rho*(T V)
def Pq(i,j,k): return -rho*S_(T[a,b,k]*V_(a,b,i,j)+T[a,b,i]*V_(a,b,j,k)+T[a,b,j]*V_(a,b,i,k) for a in R4 for b in R4)
RT=rho*T2
def Ltot(ix): return RT*Llin[ix]
PT=None
def Ptot(ix):
    global PT
    if PT is None:
        PT={}
        for q in it.combinations_with_replacement(R4,3):
            v=RT*Plin[q]+Pq(*q)
            for p in set(it.permutations(q)):PT[p]=v
    return PT[ix]
def zc(a,b): return a*b if a!=0 and b!=0 else ZERO
def grads(X,scale):  # X: list of 4 field components times scale factor
    return scale*S_(zc(X[l],gradf[l]) for l in R4),scale*S_(zc(X[l],gradK[l]) for l in R4)
def family(k):
    """(rho^2 div, rho^2 X.grad f3, rho^2 X.grad K) as polynomials"""
    D=dirs();tt=k[0]
    if tt=='F1':
        dv=T2*S_(D[l].w(k[1],k[2])[l].d for l in R4);X=[D[0].w(k[1],k[2])[l].v for l in R4];return (dv,)+grads(X,RT)
    if tt=='TTT':
        C_l=[D[l].cub(k[1],l) for l in R4];return (rho*S_(c.d for c in C_l),)+grads([c.v for c in C_l],rho**2)
    al=list(it.product(R4,repeat=3))
    if tt in('Va','Vb'):
        Ph=[D[l].Phi(k[1]) for l in R4];P0=Ph[0]
        X=[S_(zc(V_(*ix,l),P0[ix].v) for ix in al) for l in R4]
        if tt=='Va': dv=S_(zc(Ltot(ix),P0[ix].v) for ix in al)+S_(zc(V_(*ix,l),Ph[l][ix].d) for ix in al for l in R4)
        else:
            X=[lam[l]*X[l] for l in R4]
            dv=S_(zc(Ptot(ix),P0[ix].v) for ix in al)+S_(lam[l]*S_(zc(V_(*ix,l),Ph[l][ix].d) for ix in al) for l in R4)
        return (dv,)+grads(X,rho)
    if tt=='Nu':
        p=k[1];B=lp[p];Ph=[D[l].Phi(k[2]) for l in R4];P0=Ph[0]
        X=[B[m]*S_(zc(V_(*ix,m),P0[ix].v) for ix in al)-S_(B[kk]*zc(V_(i,j,kk,kk),P0[i,j,m].v) for i,j,kk in al) for m in R4]
        dv=ZERO
        for m in R4:
            for l in R4:
                b=D[m].Ad[p][l][m].d
                if b!=0: dv=dv+b*S_(zc(V_(*ix,l),P0[ix].v) for ix in al)
            for kk in R4:
                for l in R4:
                    b=D[m].Ad[p][kk][l].d
                    if b!=0: dv=dv-b*S_(zc(V_(i,j,kk,l),P0[i,j,m].v) for i in R4 for j in R4)
            dv=dv+B[m]*S_(zc(V_(*ix,m),Ph[m][ix].d) for ix in al)-S_(B[kk]*zc(V_(i,j,kk,kk),Ph[m][i,j,m].d) for i,j,kk in al)
        for a,b,c in al:
            Z=S_(B[l]*(dC[a,b,c,l,l]+R3[a,b,l,c,l]+dC[a,b,l,l,c]) for l in R4)
            dv=dv+RT*zc(P0[a,b,c].v,Z)
        return (dv,)+grads(X,rho)
def localfam():
    al=list(it.product(R4,repeat=4));o=[]
    o.append(S_(V_(*ix)**2 for ix in al)+S_(RT*zc(T[ix],Llin[ix]) for ix in it.product(R4,repeat=3)))
    o.append(S_(lam[ix[3]]*V_(*ix)**2 for ix in al)+S_(zc(T[ix],Ptot(ix)) for ix in it.product(R4,repeat=3)))
    for l in R4:
        tv=rho*S_(zc(T[ix],V_(*ix,l)) for ix in it.product(R4,repeat=3))
        o+=[tv*w[l][0],tv*w[l][1]]
    return o
