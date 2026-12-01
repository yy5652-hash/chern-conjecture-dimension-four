"""Bound the ten endpoint multipliers used by every desingularized Task 5 sector."""
import json
from fractions import Fraction as F
from math import ceil,floor
from pathlib import Path
import sector5 as S
import schur4
import radius4 as R
from endpoint4 import Quad
import cartan4 as P

PATH=Path('cartan6_local_bounds.json')

def interval(q):
    a,b=q
    x=a+b*R.root
    y=x+b*F(1,2**R.sqrtbits)
    return min(x,y),max(x,y)

def bounds(side='L',width=F(1,4096)):
    if side=='L':
        assert width==F(1,4096)
        S.balanced4.select()
        cols=S.N.project(R.full_model(with_free=True))
        # Order-zero bookkeeping entries never participate in a pivot.
        for i in range(10):cols[1+i][S.ROWS+i,0]=R.unit
        regular=S.regularize(cols)
        scale=1;prefix='cartan5_sector'
    else:
        assert side=='R'
        import right_sector6,right6
        regular=right_sector6.source(track=True)
        scale=right6.SCALE;prefix='cartan6_right_sector'
    dirs=[]
    for order,col in regular[1:]:
        coeff=[]
        for i in range(10):
            d=col.get((S.ROWS+i,0),R.zero).to_dict()
            assert all(x==0 and y==0 and n in (0,1) for x,y,n in d)
            coeff.append(Quad(*(P.fq(d[0,0,n]) if (0,0,n) in d else 0 for n in (0,1))))
        dirs.append((order,coeff))
    data=json.loads(P.ART.read_text())
    heads=[data['witness']]+json.loads(schur4.ART.read_text())['w']
    quad=lambda pair:Quad(*map(F,pair))/scale
    center=[quad(x) for x in heads[0][:10]]
    # Track a uniform dyadic midpoint for use by an independent residual cover.
    Q=2**40
    m=[round(interval(q)[0]*Q) for q in center]
    base=[max(abs(lo-F(v,Q)),abs(hi-F(v,Q))) for q,v in zip(center,m) for lo,hi in [interval(q)]]
    for (i,j),row in zip(schur4.DIRECTIONS[1:],heads[1:],strict=True):
        for k,v in enumerate(row[:10]):
            base[k]+=max(map(abs,interval(quad(v))))*width**(i+j)
    active=[(j,order,[(i,v) for i,v in enumerate(c) if v]) for j,(order,c) in enumerate(dirs) if any(c)]
    assert len(dirs)==256
    spread=[0]*10
    for sector in range(4):
        info=json.loads(Path(f'{prefix}{sector}.json').read_text())
        assert info['sector']==sector and F(info['radius'])==width
        for ws in info['w'].values():
            assert len(ws)==len(dirs) and all(type(v) is int for v in ws)
            vals=[[P.ZERO for _ in range(10)] for p in range(3)]
            for j,p,cc in active:
                for i,v in cc:vals[p][i]+=v*F(ws[j],S.Q)
            for i in range(10):
                # At each point use convexity in the bilinear vertex weights.
                err=sum(max(map(abs,interval(vals[p][i])))*width**p for p in range(3))
                spread[i]=max(spread[i],err)
    rad=[ceil((a+b)*Q) for a,b in zip(base,spread)]
    print('endpoint local midpoint', [round(x/Q,6) for x in m],flush=True)
    print('endpoint local radii', [round(x/Q,8) for x in rad],flush=True)
    return dict(quant=Q,center=m,radius=rad)

if __name__=='__main__':
    import sys
    data=bounds()
    if sys.argv[1:]==['--design']:PATH.write_text(json.dumps(data)+'\n')
    else:assert data==json.loads(PATH.read_text())
