"""Tensor Bernstein proof on radial rectangles; integer controls and explicit tails."""
import argparse
from functools import lru_cache
from fractions import Fraction as F
from math import comb,lcm
import json
from pathlib import Path
import sector5 as S
import numpy as np
from flint import fmpz_mat

C=S.C
UNIT=(F(0),F(1))
CORNERS=((0,0),(0,1),(1,0),(1,1))

@lru_cache(maxsize=256)
def weights(domain,D):
    a,b=domain
    tab=[[sum(F(comb(p,k)*comb(i,k),comb(D,k))*a**(p-k)*(b-a)**k
              for k in range(min(i,p)+1)) for p in range(D+1)] for i in range(D+1)]
    sides=[]
    for vertex in (0,1):
        rows=[]
        for i in range(D+2):
            factor=F(i if vertex else D+1-i,D+1)
            rows.append([factor*tab[i-vertex][p] if factor else F(0) for p in range(D+1)])
        sides.append(rows)
    den=lcm(*(v.denominator for side in sides for row in side for v in row))
    return [[[int(v*den) for v in row] for row in side] for side in sides],den

def controls(ts,us):
    t,td=weights(ts,S.TDEG)
    u,ud=weights(us,S.UDEG)
    out=[]
    for a,b in CORNERS:
        out.append(fmpz_mat([[t[a][i][p]*u[b][j][q] for p,q in S.MON]
                             for i in range(S.TDEG+2) for j in range(S.UDEG+2)]))
    return out,td*ud

def check_basis():
    # Compare all four weighted tensor nets to direct evaluation on an
    # asymmetric rectangle, including its boundary. Independent of witnesses.
    ts=(F(1,8),F(3,4));us=(F(1,4),F(5,8))
    nets,den=controls(ts,us)
    for x,y in [(F(2,7),F(3,5)),(F(0),F(1)),(F(1),F(0))]:
        t=ts[0]+x*(ts[1]-ts[0]);u=us[0]+y*(us[1]-us[0])
        def bern(n,p):return [comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1)]
        basis=[a*b for a in bern(S.TDEG+1,x) for b in bern(S.UDEG+1,y)]
        for (i,j),net in zip(CORNERS,nets):
            weight=(x if i else 1-x)*(y if j else 1-y)
            for k,(p,q) in enumerate(S.MON):
                assert sum(a*int(net[n,k]) for n,a in enumerate(basis))==den*weight*t**p*u**q

def certify(ts,us,polys,control_test=None):
    wt,den=controls(ts,us)
    mat=sum((w*p for w,(p,_) in zip(wt,polys)),fmpz_mat((S.TDEG+2)*(S.UDEG+2),S.ROWS))
    # The four weights are nonnegative with sum one on the rectangle.
    err=den*(max(max(e) for _,e in polys)+(S.Q << (S.BITS-80)))
    a=np.array(mat.tolist(),dtype=object)
    shift=max(0,max(int(abs(x)).bit_length() for x in a.flat)-54)
    arr=np.asarray(a>>shift,dtype=np.int64)
    bound=1+((err+(1<<shift)-1)>>shift)
    if control_test is not None:
        return control_test(arr,bound,F(den*S.Q*(1<<S.BITS),1<<shift))
    return C.positive(arr,bound)

def ratpt(t,u):return f'{t},{u}'

def run(model,sector,design,ts=UNIT,us=UNIT,path=None,control_test=None):
    path=path or Path(f'cartan5_sector{sector}.json')
    data={} if design else json.loads(path.read_text())
    if not design:
        assert data['sector']==sector and data['radius']==str(S.WIDTH) and data['domain']==list(map(str,ts+us))
    saved=data.get('w',{})
    tree=data.get('tree')
    used=set()
    @lru_cache(maxsize=64)
    def vertex(t,u):
        pt=ratpt(t,u)
        if design and pt not in saved:
            x=S.fit([model.at(t,u)])
            if x is None:raise ArithmeticError(f'vertex {sector} {pt}')
            saved[pt]=x
        x=saved[pt]
        a,e=model.polynomial(x)
        return fmpz_mat(a.tolist()),e
    count=0
    def visit(ts,us,node,depth):
        nonlocal count
        if design or node==1:
            pp=[(ts[i],us[j]) for i,j in CORNERS]
            ok=certify(ts,us,[vertex(*v) for v in pp],control_test)
            if ok:
                used.update(ratpt(*v) for v in pp);count+=1
                if design and count%40==0:print('leaves',sector,count,'latest',ts,us,flush=True)
                return 1
            if not design:raise ArithmeticError('failed control at '+str((sector,ts,us)))
        if depth>=24:raise ArithmeticError('depth exceeded '+str((ts,us)))
        if design:axis=int(ts[1]-ts[0]<us[1]-us[0])
        else:
            assert isinstance(node,list) and len(node)==3 and node[0] in (0,1)
            axis=node[0]
        interval=us if axis else ts
        mid=sum(interval)/2
        branches=[]
        for k,d in enumerate(((interval[0],mid),(mid,interval[1]))):
            branches.append(visit(ts if axis else d,d if axis else us,None if design else node[k+1],depth+1))
        return [axis,*branches]
    tree=visit(ts,us,tree,0)
    if design:
        data=dict(sector=sector,radius=str(S.WIDTH),domain=list(map(str,ts+us)),tree=tree,w={k:saved[k] for k in sorted(used)})
        path.write_text(json.dumps(data,separators=(',',':'))+'\n')
    else:assert set(saved)==used
    print('EXACT sector',sector,'radial interval',ts,'angular interval',us,'leaves',count,'vertices',len(used),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--design',action='store_true')
    p.add_argument('--sector',type=int,choices=range(4))
    args=p.parse_args()
    check_basis()
    cols=S.source()
    for i in range(4) if args.sector is None else (args.sector,):
        run(S.coefficients(cols,i),i,args.design)
