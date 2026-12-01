"""Certify the ordinary right-hand prism outside a Cartan square."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
from hashlib import sha256
import numpy as np
import check_exact as C
import far4 as E
import transfer6 as T
import right6

def compact_limbs(pair):
    a,b=[np.ascontiguousarray(n.transpose(1,2,0).reshape(-1,len(C.inds))) for n in pair]
    indices={};take=[];slots=[]
    for j,(x,y) in enumerate(zip(a,b)):
        k=(x.tobytes(),y.tobytes())
        if k not in indices:indices[k]=len(take);take.append(j)
        slots.append(indices[k])
    slots=np.array(slots)
    def expand(pair):
        return tuple(np.ascontiguousarray(n[:,slots].reshape(len(C.inds),3,-1)) for n in pair)
    out=tuple(np.ascontiguousarray(n[take].T) for n in (a,b))
    assert all(np.array_equal(n,m) for n,m in zip(expand(out),pair))
    return out,expand

def run(design,radius):
    if design:import design2 as D
    cols=[[k,[[i,j,str(F(v)/right6.SCALE)] for i,j,v in cc]] for k,cc in T.columns('R')]
    digest=sha256(repr(cols).encode()).hexdigest()
    entries,fields=C.flatten(C.make_model(cols));loc=C.locations(fields)
    net,expand=compact_limbs(C.root_net(entries,F(100,1201),F(1,12),20,E.GUARD))
    path=Path('right6_outer.json')
    data={} if design else json.loads(path.read_text())
    if not design:assert data['radius']==str(radius) and data['model']==digest
    ws=data.get('w',{});count=holes=0
    def visit(n,vs,err,node,depth):
        nonlocal count,holes
        if all(E.inside(E.physical(v),radius) for v in vs):
            assert design or node==0
            holes+=1;return 0
        if (design and depth>=4) or (not design and type(node) is int):
            hi,lo=expand(n)
            weights=[]
            for i,v in zip(E.CORNERS,vs):
                k=T.key(v)
                if k not in ws:
                    assert design
                    two=[]
                    for j in (0,2):
                        val=hi[i,j].astype(float)+lo[i,j]/float(1<<E.GUARD)
                        m,w=D.witness(val,loc,T.Q)
                        if m<=0 and not E.inside(E.physical(v),radius):
                            p=(*map(float,E.physical(v)),12.01 if j==0 else 12.)
                            cp=Path('cache/right6_cuts.json')
                            prev=json.loads(cp.read_text()) if cp.exists() else []
                            if list(p) not in prev:cp.write_text(json.dumps(prev+[p]))
                            from cuts6 import add
                            add([p],np.array([float(F(s)) for k,cc in cols for i,j,s in cc]))
                            raise ArithmeticError(f'right global candidate, vertex {E.physical(v)} index {j}, margin {m}')
                        two.append(w.tolist())
                    ws[k]=two
                weights.append(ws[k])
            w=np.array(weights,np.int64)
            assert w.shape==(3,2,10+C.K) and C.magnitude(w)<=T.Q*2**17
            weight=1+max(sum(abs(int(v)) for v in row)//T.Q for row in w.reshape(6,-1))
            cap=(C.magnitude(hi)+1)*(weight+4)
            shift=max(0,min(E.GUARD,58-cap.bit_length()))
            full=(hi<<shift)+(lo>>(E.GUARD-shift))
            exact_error=1+(err+(1<<(E.GUARD-shift))-1)//(1<<(E.GUARD-shift))
            # The general product uses the last field for homogeneous Gram
            # shifts. There are no additional endpoint-local columns here.
            empty=np.array([],int)
            extra=loc[:-1]+[(empty,empty)]*10+loc[-1:]
            mat,b=T.matrices(full,extra,np.zeros((3,10),np.int64),w,exact_error)
            if design:tag=1 if C.positive(mat,b) else 2 if C.lift(mat,b) else 0
            else:
                assert node in (1,2)
                assert C.positive(mat,b) if node==1 else C.lift(mat,b)
                tag=node
            if tag:
                count+=1
                if count%400==0:print('strict ordinary right leaves',count,flush=True)
                return tag
        if depth>=37:raise ArithmeticError(f'right spatial depth at {list(map(E.physical,vs))}')
        axis=D.axis_of(vs) if design else node[0]
        assert axis in range(3)
        return [axis]+[visit(nn,vv,err+C.D,None if design else node[j+1],depth+1)
                       for j,(nn,vv) in enumerate(zip(E.subdivide(n,axis),C.children(vs,axis)))]
    tree=visit(net,C.verts0,1,data.get('tree'),0)
    if design:path.write_text(json.dumps(dict(radius=str(radius),model=digest,tree=tree,w=ws),separators=(',',':'))+'\n')
    print('EXACT right ordinary chamber exterior',count,'strict leaves and',holes,'central leaves, radius',radius,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--design',action='store_true')
    p.add_argument('--radius',type=F,default=F(1,256))
    a=p.parse_args();run(a.design,a.radius)
