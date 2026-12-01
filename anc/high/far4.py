"""Exact spatial Bernstein cover of the chamber exterior for the balanced S=12 candidate."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
import time

import numpy as np
import balanced4
import away4 as A
import check_exact as C
from cartan4 import rat

ART=Path('cartan4_exterior.json')
R=F(1,256)
PREC=22
GUARD=28
WQ=2**32
CORNERS=[C.I[tuple(C.D*int(i==j) for i in range(3))] for j in range(3)]
SRC=[]
for v in range(3):
    oo=[];ii=[];weights=[]
    for j,a in enumerate(C.O):
        if a[v]:
            p=list(a);p[v]-=1
            oo.append(j);ii.append(C.I[tuple(p)]);weights.append(a[v])
    SRC.append(tuple(map(np.array,(oo,ii,weights))))


def product(n,p,quant=WQ):
    p=np.asarray(p,dtype=np.int64)
    a,b=C.magnitude(n),C.magnitude(p)
    assert (a//quant+1)*b+(quant-1)*(b//quant+1)+quant<C.INTMAX
    nr=n%quant
    if quant==WQ:
        lo=((nr.astype(np.uint64)*(p%quant).astype(np.uint64)) >> np.uint64(32)).astype(np.int64)
    else:
        assert quant==2**40
        r=p%quant;h=2**20
        n1,n0=nr//h,nr%h;p1,p0=r//h,r%h
        lo=n1*p1+(n1*p0+n0*p1+(n0*p0)//h)//h
    return (n//quant)*p+nr*(p//quant)+lo


def subdivide(n,axis):
    hi,lo=n
    hh=[hi.copy(),hi.copy()];ll=[lo.copy(),lo.copy()]
    h=hi.copy();l=lo.copy()
    for src,adj,li,ls,ri,rs in C.split_idx(axis):
        tail=l[src]+l[adj]
        head=h[src]+h[adj]+(tail>>GUARD)
        h[src]=head//2
        l[src]=((head&1)<<(GUARD-1))+((tail%2**GUARD)//2)
        hh[0][li]=h[ls];hh[1][ri]=h[rs];ll[0][li]=l[ls];ll[1][ri]=l[rs]
    return list(zip(hh,ll))


def matrices(pair,loc,ws,err,quant=WQ,*,with_scale=False):
    hi,lo=pair
    # Recover a locally scaled net from high-precision root/subdivision limbs.
    factor=1+max(sum(abs(int(p)) for p in w)//quant for w in ws)
    cap=(C.magnitude(hi)+1)*(factor+4)
    shift=max(0,min(GUARD,58-cap.bit_length()))
    n=(hi<<shift)+(lo>>(GUARD-shift))
    err=1+(err+(1<<(GUARD-shift))-1)//(1<<(GUARD-shift))
    acc=np.zeros((len(C.O),C.offsets[-1]),dtype=np.int64)
    field=[C.magnitude(n[:,ii]) for ii,_ in loc]
    bound=0
    for v,w in enumerate(ws):
        assert sum(abs(int(x)) for x in w[10:])<C.INTMAX//2
        g=C.gram_poly(w[10:])
        scale=quant+sum(abs(int(p)) for p in w[:10])+C.magnitude(g)
        limit=field[0]+sum((f*abs(int(p))+quant-1)//quant for f,p in zip(field[1:11],w[:10]))
        limit+=(field[11]*C.magnitude(g)+quant-1)//quant
        assert 2*limit+20<C.INTMAX//2
        c=np.zeros((len(n),len(C.monos)),dtype=np.int64)
        for j,(ii,mi) in enumerate(loc[:11]):
            a=n[:,ii]
            c[:,mi]+=a if j==0 else product(a,w[j-1],quant)
        mat=product(n[:,loc[-1][0]],g[None,:],quant)
        mat[:,C.first]+=c
        mat*=-C.factor
        oo,ii,wt=SRC[v]
        a=mat[ii];dv=C.D+1
        acc[oo]+=(a//dv)*wt[:,None]+((a%dv)*wt[:,None]//dv)
        bound=max(bound,(2*err*scale+quant-1)//quant+22)
    if with_scale:return acc,bound+3,1<<(PREC+shift)
    return acc,bound+3


def wide_matrices(pair,loc,ws,err,quant,*,with_scale=False):
    # Keep the complete limbs and dyadic multipliers through the polynomial
    # product. Only the final signed matrix controls are rounded to int64.
    hi,lo=pair
    n=hi.astype(object)*(1<<GUARD)+lo
    acc=np.zeros((len(C.O),C.offsets[-1]),dtype=object)
    bound=0
    for v,w in enumerate(ws):
        assert sum(abs(int(x)) for x in w[10:])<C.INTMAX//2
        g=C.gram_poly(w[10:])
        c=np.zeros((len(n),len(C.monos)),dtype=object)
        for j,(ii,mi) in enumerate(loc[:11]):
            c[:,mi]+=n[:,ii]*(quant if j==0 else int(w[j-1]))
        mat=n[:,loc[-1][0]]*g.astype(object)
        mat[:,C.first]+=c
        mat*=-C.factor
        oo,ii,wt=SRC[v]
        acc[oo]+=mat[ii]*wt[:,None]
        bound=max(bound,2*err*(quant+sum(abs(int(x)) for x in w[:10])+C.magnitude(g))*(C.D+1))
    shift=max(0,C.magnitude(acc).bit_length()-56)
    result=np.asarray(acc>>shift,np.int64),1+(bound+(1<<shift)-1)//(1<<shift)
    if with_scale:return result+(F((quant*(C.D+1))<<(PREC+GUARD),1<<shift),)
    return result


def physical(v):
    a,b,c=map(F,v)
    d=a+3*b/4+5*c/8
    return (3*b/4+5*c/8)/d,(5*c/8)/d


def inside(p,radius=R):
    y,z=p
    return z<radius and (y+radius)**2>F(1,2) and (y<radius or (y-radius)**2<F(1,2))


def detect(entries,fields,p):
    rows=C.values_at(entries,fields,(*p,F(1,12)))
    w=A.separator(rows)
    if w is not None:
        A.ART.write_text(json.dumps(dict(S='12/1',c='1/1',point=list(map(rat,p)),
              moments=[rat(A.P.fq(a)) for a in w]),separators=(',',':'))+'\n')
        print('EXACT obstruction at',p,flush=True)
        return True
    return False


def screen(n,loc,entries,fields):
    import design2 as D
    s=64
    grid=[(i,j,s-i-j) for i in range(s+1) for j in range(s+1-i)]
    powers=np.array(C.inds)
    multi=np.array([C.multi(p) for p in C.inds])
    root=n.astype(float)
    stored={};bad=[];lowest=float('inf')
    for off in range(0,len(grid),48):
        batch=grid[off:off+48];bc=np.array(batch)/s
        vals=(np.prod(bc[:,None,:]**powers[None,:,:],2)*multi)@root
        for ix,val in zip(batch,vals):
            v=tuple(F(k,s) for k in ix)
            t,w=D.witness(val,loc,WQ);stored[v]=w
            if not inside(physical(v)):
                lowest=min(lowest,t)
                if t<0:bad.append((t,physical(v)))
    print('exterior grid',len(grid),'minimum',lowest,'negative',len(bad),flush=True)
    for _,p in sorted(bad):
        if detect(entries,fields,p):raise ArithmeticError('global candidate excluded')
    return stored


def main(design,radius=R):
    if design:import design2 as D
    balanced4.select()
    entries,fields=A.model();loc=C.locations(fields)
    n=tuple(x[:,0].copy() for x in C.root_net(entries,F(1,12),F(1,12),PREC,GUARD))
    start=time.monotonic()
    assert 0<radius<=R and radius.numerator==1
    refined=radius<R
    quant=2**40 if refined else WQ
    artifact=Path(f'cartan4_exterior_{radius.denominator}.json') if refined else ART
    if design and not refined:
        stored=screen(n[0],loc,entries,fields);tree=None
    else:
        data=json.loads((ART if design else artifact).read_text())
        assert data['S']=='12/1' and data['radius']==rat(R if design else radius) and data['precision']==PREC and data['guard']==GUARD
        tree=data['tree'];stored={}
        for key,w in data['w'].items():
            v=tuple(C.rational(x) for x in key.split(','))
            vals=[C.rational(x)*quant for x in w]
            assert len(vals)==10+C.K and all(x.denominator==1 and abs(x)<=2**17*quant for x in vals)
            stored[v]=np.array(list(map(int,vals)),np.int64)
    used=set();leaves=skips=0;done=F(0)
    def contains_hole(node):
        return (contains_hole(node[1]) or contains_hole(node[2])) if isinstance(node,list) else node==0
    def count(node):
        return count(node[1])+count(node[2]) if isinstance(node,list) else 1
    if design and refined:used.update(stored)
    def walk(net,vs,err,depth,node):
        nonlocal leaves,skips,done
        if design and refined and node is not None and not contains_hole(node):
            done+=F(1,2**depth);leaves+=count(node)
            return node
        inherited=design and refined and isinstance(node,list)
        hole=all(inside(physical(v),radius) for v in vs)
        if (design and hole) or (not design and node==0):
            assert hole
            skips+=1;done+=F(1,2**depth)
            return 0
        if ((design and depth>=3 and not inherited) or (not design and type(node) is int and node in (1,2,3,4))):
            ws=[]
            for i,v in zip(CORNERS,vs):
                if v not in stored:
                    if not design:raise ValueError('missing witness')
                    t,w=D.witness(net[0][i],loc,quant)
                    if t<0 and not inside(physical(v),radius):
                        if detect(entries,fields,physical(v)):raise ArithmeticError('global candidate excluded')
                    stored[v]=w
                ws.append(stored[v])
            mat,b=matrices(net,loc,ws,err,quant)
            if design:
                tag=1 if C.positive(mat,b) else 2 if C.lift(mat,b,spatial=True) else None
                if tag is None and refined and depth>=23:
                    exact,eb=wide_matrices(net,loc,ws,err,quant)
                    tag=3 if C.positive(exact,eb) else 4 if C.lift(exact,eb,spatial=True) else None
            else:
                if node in (3,4):mat,b=wide_matrices(net,loc,ws,err,quant)
                assert C.positive(mat,b) if node in (1,3) else C.lift(mat,b,spatial=True)
                tag=node
            if tag:
                leaves+=1;done+=F(1,2**depth);used.update(vs)
                if design and leaves%400==0:print('exterior prisms',leaves,'volume processed',float(done),flush=True)
                return tag
        if depth>48:raise ArithmeticError(f'unresolved near {list(map(physical,vs))}')
        if not design:assert type(node) is list and len(node)==3 and type(node[0]) is int and node[0] in range(3)
        axis=D.axis_of(vs) if design and not inherited else node[0]
        vv=C.children(vs,axis);nn=subdivide(net,axis)
        return [axis]+[walk(nn[i],vv[i],err+C.D,depth+1,None if design and not inherited else node[1+i]) for i in (0,1)]
    result=walk(n,C.verts0,1,0,tree)
    assert done==1
    if design:
        out={','.join(map(rat,map(F,v))):[rat(F(int(x),quant)) for x in stored[v]] for v in sorted(used)}
        artifact.write_text(json.dumps(dict(S='12/1',radius=rat(radius),precision=PREC,guard=GUARD,tree=result,w=out),separators=(',',':'))+'\n')
    else:assert used==set(stored)
    print('EXACT exterior',leaves,'strict leaves',skips,'interior leaves; radius',radius,'seconds',time.monotonic()-start,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--design',action='store_true')
    p.add_argument('--radius',type=F,default=R)
    args=p.parse_args();main(args.design,args.radius)
