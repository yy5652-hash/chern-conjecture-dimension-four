"""Exact endpoint transfer. The residual has a strictly positive margin at t=0."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
from math import ceil
import numpy as np
import check_exact as C
import exactfam as X
import far4 as E
import cartan4 as P

Q=1<<40
E0=F(1,12)
FAR={'L':F(1199,100),'R':F(1201,100)}
COUPLED=list(range(1,11))
PREC=21
CORNERS=E.CORNERS

def columns(side):
    if side=='L':
        path=Path('cartan4_balanced.json')
        seed=P.all_fields()
    else:
        from right6 import seed as right_seed,SCALE,artifact
        path=artifact('fiber')
        info=json.loads(path.read_text())
        assert info['seed_scale']==SCALE
        seed=right_seed(Path(info['seed']))
    data=json.loads(path.read_text())
    corrections={(C.deep_tuple(k),i,j):F(v) for k,i,j,v in data['corrections']}
    return P.update(seed,corrections)

def root(side,far):
    cols=columns(side)
    scale=1
    if side=='R':
        from right6 import SCALE
        scale=SCALE
        cols=[[k,[[i,j,str(F(v)/scale)] for i,j,v in cc]] for k,cc in cols]
    polys=C.make_model(cols)
    gk=X.rho**2*X.s**4*X.T2*X.S_(v*v for v in X.gradK)*C.fq(F(1,scale))
    entries,fields=C.flatten(polys+[gk])
    # flatten appends the Gram normalization tagged 11; the extra GK also has
    # tag 11, in the preceding rows.
    theta=[C.ctx.constant(0) for _ in C.monos]
    local=[{} for _ in range(10)]
    delta=C.fq(1/far-E0)
    c0=C.ctx.constant(C.fq(E0))
    chart=c0+delta*C.E
    def at(d):
        return C.ctx.from_dict(d).compose(C.Y,C.Z,chart)
    def diff(p):
        v=p.compose(C.Y,C.Z,C.ctx.constant(0))
        out,rem=divmod(p-v,C.E)
        assert not rem
        r=(1-C.E)*out
        assert C.E*r==(1-C.E)*(p-v)
        return r
    for d,(f,m) in zip(entries[:-1],fields[:-1]):
        p=at(d)
        if f==0:theta[m]=p+diff(p)
        elif f==11:theta[m]=theta[m]+diff(p)
        else:local[f-1][m]=p
    records=[(0,m,p) for m,p in enumerate(theta) if p]
    for i,values in enumerate(local):
        for m,p in values.items():
            records.append((1+i,m,p))
            a=diff(p)
            if a:records.append((11+i,m,a))
    records.append((21,0,at(entries[-1]).compose(C.Y,C.Z,C.ctx.constant(1))))
    net=C.root_net([p.to_dict() for f,m,p in records],F(0),F(1),PREC)
    loc=[
        (np.array([k for k,(j,m,p) in enumerate(records) if j==f],int),
         np.array([m for j,m,p in records if j==f],int)) for f in range(22)]
    return net,loc

def values(n,loc,w0):
    # Numerical proposal only. All subsequent controls use integer data.
    val=np.zeros((11,len(C.monos)))
    for j in range(21):
        ids,ms=loc[j]
        if j<=10:val[j,ms]=n[ids]
        else:val[0,ms]+=n[ids]*(w0[j-11]/Q)
    out=np.r_[val.ravel(),n[loc[-1][0]]]
    flat=[(np.arange(len(C.monos))+i*len(C.monos),np.arange(len(C.monos))) for i in range(11)]
    return out,flat+[(np.array([11*len(C.monos)]),np.array([0]))]

def matrices(net,loc,w0,ww,err,rad=None):
    # w0 is a triangular affine interpolant. A supplied radius bounds its
    # entrywise departure from that interpolant at *every* spatial point.
    net=net.reshape(-1,net.shape[-1])
    size=[C.magnitude(net[:,ii]) if len(ii) else 0 for ii,_ in loc]
    acc=np.zeros((len(C.O)*4,len(C.factor)),np.int64)
    debit=0
    for v in range(3):
        for t in (0,1):
            w=ww[v,t]
            a=[int(k) for k in w[:10]]+[int(k) for k in w0[v]]
            assert sum(abs(int(x)) for x in w[10:])<C.INTMAX//2
            g=C.gram_poly(w[10:])
            gm=C.magnitude(g)
            bound=size[0]+sum((s*abs(k)+Q-1)//Q for s,k in zip(size[1:-1],a))+(size[-1]*gm+Q-1)//Q+40
            assert 2*bound<C.INTMAX//3
            c=np.zeros((len(net),len(C.monos)),np.int64)
            for j,(ii,mi) in enumerate(loc[:-1]):
                if len(ii) and (not j or a[j-1]):
                    c[:,mi]+=net[:,ii] if not j else E.product(net[:,ii],a[j-1],Q)
            mat=E.product(net[:,loc[-1][0]],g[None,:],Q)
            mat[:,C.first]+=c
            mat*=-C.factor
            oo,ii,wt=C.src(v,t)
            m=mat[ii];dv=(C.D+1)*3
            acc[oo]+=(m//dv)*wt[:,None]+(m%dv)*wt[:,None]//dv
            debit=max(debit,(2*err*(Q+sum(map(abs,a))+gm)+Q-1)//Q+42+6)
    if rad is not None:
        debit+=sum(ceil(2*(s+err)*r/Q) for s,r in zip(size[11:21],rad))
    return acc,debit

def key(v):return ','.join(str(F(x)) for x in v)

def compact(net):
    # Identical rounded spatial columns stay identical under all dyadic
    # subdivisions. No sign changes or approximate column identifications.
    a=np.ascontiguousarray(net.transpose(1,2,0).reshape(-1,len(C.inds)))
    index={};chosen=[];slots=[]
    for i,col in enumerate(a):
        k=col.tobytes()
        if k not in index:
            index[k]=len(chosen);chosen.append(i)
        slots.append(index[k])
    tab=np.ascontiguousarray(a[chosen].T)
    slots=np.array(slots,int)
    def expand(n):
        return np.ascontiguousarray(n[:,slots].reshape(len(C.inds),3,-1))
    assert np.array_equal(expand(tab),net)
    return tab,expand

def cartan_square_cover(vs,radius):
    # The positive projective chart maps each simplex onto the convex hull
    # of its three physical vertices. Discard only a strict separating wall.
    xy=[E.physical(v) for v in vs]
    if (all((y+radius)**2<F(1,2) for y,z in xy) or
        all(y>radius and (y-radius)**2>F(1,2) for y,z in xy) or
        all(z>radius for y,z in xy)):
        return 1
    if max(max(a)-min(a) for a in zip(*xy))<=radius:
        return 0
    def length(j):
        return sum((a-b)**2 for a,b in zip(xy[(j+1)%3],xy[(j+2)%3]))
    axis=max(range(3),key=length)
    return [axis]+[cartan_square_cover(child,radius) for child in C.children(vs,axis)]

def exterior(side,far,design,core=False,square=None):
    if design:import design2 as D
    assert side=='L' or (side=='R' and core)
    suffix=''
    if side=='R':
        from hashlib import sha256
        suffix='_'+sha256(repr(columns(side)).encode()).hexdigest()[:16]
    cache=Path('cache')/f'transfer6_{side}_{far.numerator}_{far.denominator}{suffix}.npz'
    if design and cache.exists():
        with np.load(cache) as stored:
            net=stored['net']
            loc=[(stored[f'i{i}'],stored[f'm{i}']) for i in range(22)]
    else:
        net,loc=root(side,far)
        if design:np.savez(cache,net=net,**{f'{p}{i}':v for i,pair in enumerate(loc) for p,v in zip('im',pair)})
    net,expand=compact(net)
    if square is None:
        prior=json.loads(Path('cartan4_exterior_4096.json' if side=='L' else 'right6_outer.json').read_text())
    else:
        assert side=='R' and core and 0<square<1
        prior=dict(radius=str(square),tree=cartan_square_cover(C.verts0,square))
    radius=F(prior['radius'])
    if side=='L':assert radius==F(1,4096)
    region='core' if core else 'exterior'
    data_path=Path(f'transfer6_{region}_{side}.json')
    if core:
        central=json.loads(Path('cartan6_local_bounds.json' if side=='L' else 'cartan6_right_bounds.json').read_text())
        assert central['quant']==Q
    data={} if design else json.loads(data_path.read_text())
    if not design:assert data['far']==str(far)
    base={}
    for k,ws in (() if core else prior['w'].items()):
        w=[F(x)*Q for x in ws[:10]]
        assert all(x.denominator==1 for x in w)
        base[tuple(map(F,k.split(',')))]=tuple(map(int,w))
    saved=data.get('w',{})
    count=holes=0
    def walk(old,node,n,vs,err,ws=None,depth=0):
        nonlocal count,holes
        if isinstance(old,list):
            if core and not has_hole(old):
                assert design or node is None
                return None
            assert design or isinstance(node,list) and len(node)==2
            axis=old[0]
            return [walk(old[j+1],None if design else node[j],nn,vv,err+C.D)
                    for j,(nn,vv) in enumerate(zip(C.child_nets(n,axis),C.children(vs,axis)))]
        if core and old!=0:
            assert old in (1,2,3,4) and (design or node is None)
            return None
        if old==0 and ws is None:
            assert square is not None or all(E.inside(E.physical(v),radius) for v in vs)
            holes+=1
            if not core:
                assert design or node==0
                return 0
            # The whole box of admissible endpoint multipliers belongs to the
            # convex hull of these 20 fixed vectors (scaled cross-polytope).
            # Feasibility is convex jointly in endpoint and residual weights.
            points=[]
            from itertools import product
            # The first two local coefficients contribute to the signed
            # genuine-jet derivative. On the right keep their exact box
            # intervals and enclose only the remaining eight by a cross-polytope.
            fixed=2 if side=='R' else 0
            expected=(1<<fixed)*2*(10-fixed)
            assert design or type(node) is dict and set(node)=={'extremes'} and len(node['extremes'])==expected
            for signs in product((-1,1),repeat=fixed):
                mid=list(central['center'])
                for j,sgn in enumerate(signs):mid[j]+=sgn*central['radius'][j]
                for j in range(fixed,10):
                    for sign in (-1,1):
                        w=list(mid)
                        w[j]+=sign*(10-fixed)*central['radius'][j]
                        points.append(walk(old,None if design else node['extremes'][len(points)],
                                           n,vs,err,[w]*3,depth))
            return {'extremes':points}
        assert old in (0,1,2,3,4)
        if ws is None:ws=[base[v] for v in vs]
        if design or type(node) is int:
            full=expand(n)
            w0=np.array([[round(k) for k in row] for row in ws],np.int64)
            ww=[]
            for i,v,r in zip(CORNERS,vs,w0):
                # When inherited witnesses disagree at a T-junction the residual
                # may still reuse the same new proposal. Acceptance uses ws.
                k=key(v)+((';'+','.join(map(str,r))) if core else '')
                if k not in saved:
                    assert design
                    weights=[]
                    for j in (0,2):
                        val,ls=values(full[i,j],loc,r)
                        margin,w=D.witness(val,ls,Q)
                        if margin<=0:
                            raise ArithmeticError(f'endpoint residual at {E.physical(v)}, control {j}, margin {margin}')
                        weights.append(w.tolist())
                    saved[k]=weights
                ww.append(saved[k])
            rad=[int(any(F(r[j]).denominator!=1 for r in ws)) for j in range(10)]
            w=np.array(ww,dtype=np.int64)
            assert w.shape==(3,2,10+C.K) and C.magnitude(w)<=2**17*Q
            mat,b=matrices(full,loc,w0,w,err,rad)
            if design:
                tag=1 if C.positive(mat,b) else 2 if C.lift(mat,b) else 0
            else:
                assert node in (1,2)
                assert C.positive(mat,b) if node==1 else C.lift(mat,b)
                tag=node
            if tag:
                count+=1
                if count%400==0:print(region,'residual',count,flush=True)
                return tag
        if depth>=10:raise ArithmeticError(f'spatial refinement at {vs}')
        axis=D.axis_of(vs) if design else node[0]
        assert axis in range(3)
        a,b=(axis+1)%3,(axis+2)%3
        mid=[(F(u)+v)/2 for u,v in zip(ws[a],ws[b])]
        out=[]
        for j,(nn,vv) in enumerate(zip(C.child_nets(n,axis),C.children(vs,axis))):
            w=list(ws);w[(b,a)[j]]=mid
            out.append(walk(old,None if design else node[j+1],nn,vv,err+C.D,w,depth+1))
        return [axis,*out]
    def has_hole(tree):
        return (has_hole(tree[1]) or has_hole(tree[2])) if isinstance(tree,list) else tree==0
    tree=walk(prior['tree'],data.get('tree'),net,C.verts0,1)
    assert holes>0
    if side=='L':assert holes==11
    if design:data_path.write_text(json.dumps(dict(tree=tree,far=str(far),w=saved),separators=(',',':'))+'\n')
    print('EXACT residual on',region,count,'leaves;',holes,'central triangles',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--design',action='store_true')
    p.add_argument('--core',action='store_true')
    p.add_argument('--far',type=F,default=FAR['L'])
    a=p.parse_args()
    exterior('L',a.far,a.design,a.core)
