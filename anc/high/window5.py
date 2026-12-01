"""Continue the two strict slabs in reciprocal S using their frozen vectors and spatial trees."""
import argparse
import os
os.environ['OMP_NUM_THREADS']='2'
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[key]='1'
from fractions import Fraction as F
from pathlib import Path
import json
import numpy as np
import check_exact as C

OUTER={'L':F('11.99'),'R':F('12.01')}
TARGET={'L':F('11.995'),'R':F('12.0075')}
CORNER=[C.I[tuple(C.D*int(i==j) for i in range(3))] for j in range(3)]

def key(v,e):
    return ','.join(f'{x.numerator}/{x.denominator}' for x in (*v,e))

def run(side,design):
    if design:import design2 as D
    outer=OUTER[side]
    fname=Path(f'certificate5_{side}.json')
    old=json.loads(Path(f'cover_4_{side}.json').read_text())
    old_es=C.interval(old['S'])
    assert outer==old_es[side=='L']
    coeff=f'coeff_4_{side}.json'
    data={} if design else json.loads(fname.read_text())
    if not design:
        assert data['coefficients']==coeff and data['old_cover']==f'cover_4_{side}.json' and F(data['target'])==TARGET[side]
    entries,fields=C.flatten(C.make_model(json.loads(Path(coeff).read_text())))
    loc=C.locations(fields);outer_e=1/outer
    near_e=1/TARGET[side]
    es=tuple(sorted((outer_e,near_e)))
    near_idx=es.index(near_e)
    net=C.root_net(entries,*es,22)
    stored={} if design else data['w']
    oldw={}
    used=set();levels=[];leaves=0
    def prior(v,values):
        k=key(v,outer_e)
        if k not in old['witnesses']:
            if design and k not in stored:
                margin,w=D.witness(values,loc)
                if margin<=0:raise ArithmeticError(f'outer endpoint {k}')
                stored[k]=w.tolist()
            vals=stored[k]
            assert len(vals)==10+C.K and all(type(x) is int and abs(x)<=2**39 for x in vals)
            used.add(k)
            return np.array(vals,dtype=np.int64)
        if k not in oldw:
            vals=[C.rational(x)*C.Q for x in old['witnesses'][k]]
            assert len(vals)==10+C.K and all(x.denominator==1 and abs(x)<=2**39 for x in vals)
            oldw[k]=np.array(list(map(int,vals)),dtype=np.int64)
        return oldw[k]
    def test(n,vs,err,wt,branch=None):
        M,b=C.get_matrices(n,loc,wt,err)
        if branch is None:
            if C.positive(M,b):return 1
            return 2 if C.lift(M,b) else 0
        assert type(branch) is int and branch in (1,2)
        assert C.positive(M,b) if branch==1 else C.lift(M,b)
        return branch
    def leaf(n,vs,err,node,depth=0):
        nonlocal leaves
        def split():
            if depth>=12:raise ArithmeticError(f'unresolved spatial cell {vs}')
            axis=D.axis_of(vs) if design else node['axis']
            assert type(axis) is int and axis in range(3)
            cells=C.children(vs,axis);nets=C.child_nets(root,axis)
            return dict(axis=axis,children=[leaf(nets[i],cells[i],base_err+C.D,None if design else node['children'][i],depth+1) for i in (0,1)])
        root=n;base_err=err
        if not design and isinstance(node,dict):
            assert set(node)=={'axis','children'} and len(node['children'])==2
            return split()
        baseline=np.array([prior(v,n[i,2*(1-near_idx)]) for v,i in zip(vs,CORNER)])
        fixed=np.repeat(baseline[:,None,:],2,axis=1)
        level=0
        if not design:
            assert isinstance(node,list) and len(node)==3
            stop,replace,_=node
            assert type(stop) is int and 0<=stop<=23 and type(replace) is int and replace in (0,1)
        while True:
            e=outer_e+(near_e-outer_e)/2**level
            if not design and level<stop:
                pass
            elif design or not replace:
                tag=test(n,vs,err,fixed,None if design else node[2])
                if tag:result=[level,0,tag];break
            if design or level==stop:
                ws=[];keys=[]
                for v,i in zip(vs,CORNER):
                    k=key(v,e)
                    if design and k not in stored:
                        margin,ww=D.witness(n[i,2*near_idx],loc)
                        stored[k]=ww.tolist() if margin>0 and max(map(abs,ww))<=2**39 else None
                    vals=stored[k]
                    if vals is None and design:break
                    assert len(vals)==10+C.K and all(type(x) is int and abs(x)<=2**39 for x in vals)
                    ws.append(vals);keys.append(k)
                if len(ws)==3:
                    w=fixed.copy();w[:,near_idx]=ws
                    tag=test(n,vs,err,w,None if design else node[2])
                    if tag:
                        used.update(keys)
                        result=[level,1,tag];break
            if not design and level>=stop:raise ArithmeticError('incorrect leaf')
            if design and ((level==0 and depth<2 and len(ws)==3) or level>=15):
                return split()
            n=C.child_nets(n,3)[1-near_idx];err+=2;level+=1
        levels.append(level);leaves+=1
        if design and (level>max(levels[:-1],default=0) or leaves%300==0):
            print(side,'leaf',leaves,'worst reciprocal bisections',max(levels),flush=True)
        return result
    def visit(tree,n,vs,err,node):
        if type(tree) is int:
            assert tree in (1,2)
            return leaf(n,vs,err,node)
        axis=tree[0]
        assert len(tree)==3 and type(axis) is int and axis in range(3)
        if not design:assert isinstance(node,list) and len(node)==2
        cells=C.children(vs,axis);nets=C.child_nets(n,axis)
        return [visit(tree[i+1],nets[i],cells[i],err+C.D,None if design else node[i]) for i in (0,1)]
    tree=visit(old['tree'],net,C.verts0,1,None if design else data['leaves'])
    stop=1/(outer_e+(near_e-outer_e)/2**max(levels))
    bounds=list(map(str,sorted((outer,stop))))
    if design:
        data=dict(S=bounds,target=str(TARGET[side]),coefficients=coeff,old_cover=f'cover_4_{side}.json',
                  leaves=tree,w={k:stored[k] for k in sorted(used)})
        fname.write_text(json.dumps(data,separators=(',',':'))+'\n')
        with Path('REPORT_CODEX5.md').open('a') as h:
            h.write(f'\nStrict {side} extension [{bounds[0]}, {bounds[1]}] passed exact construction on {leaves} spatial leaves. [{side} manifest]({fname})\n')
    else:assert data['S']==bounds and set(stored)==used
    print('EXACT strict',side,bounds,'inner endpoint',float(stop),leaves,'leaves',len(used),'new vertex witnesses',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('side',choices=OUTER);p.add_argument('--design',action='store_true')
    a=p.parse_args();run(a.side,a.design)
