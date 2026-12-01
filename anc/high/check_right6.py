"""Assemble or replay the right exterior and the explicit central square."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
import os
from hashlib import sha256
import right6
import right_outer6
import right_sector6
import local6
import transfer6
import schur4

LOCAL=Path('certificate6_R_local.json')
OUTER=Path('right6_outer.json')
WHOLE=Path('certificate6_R.json')
FAR=F(1201,100)

def setup(radius):
    os.environ['CHERN6_RIGHT_PREFIX']='cartan6_final_right'
    assert 0<radius<1 and 12<F(11536806,960625)<=FAR
    right_sector6.setup()
    info=json.loads(right6.P.ART.read_text())
    cols=[[k,[[i,j,str(F(v)/right6.SCALE)] for i,j,v in cc]] for k,cc in transfer6.columns('R')]
    return dict(side='R',S=['12',str(FAR)],closed=[False,True],seed=info['seed'],
                fiber=right6.P.ART.name,radius=str(radius),model=sha256(repr(cols).encode()).hexdigest(),
                core='transfer6_core_R.json',bounds='cartan6_right_bounds.json')

def core(design,radius):
    spec=setup(radius)
    if not design:
        assert spec==json.loads(LOCAL.read_text())
        right6.P.replay()
        schur4.main(False)
        right6.slope(False)
    right_sector6.run(radius,design)
    boundpath=Path(spec['bounds'])
    b=local6.bounds('R',radius)
    if design:boundpath.write_text(json.dumps(b)+'\n')
    else:assert b==json.loads(boundpath.read_text())
    transfer6.exterior('R',FAR,design,True,square=radius)
    if design:LOCAL.write_text(json.dumps(spec,indent=2)+'\n')
    print('EXACT right window on the closed Cartan square of radius',radius,flush=True)

def assemble(design):
    if design and not (OUTER.exists() and LOCAL.exists()):
        print('Assembly awaits the other exact piece.',flush=True)
        return
    info=json.loads(OUTER.read_text())
    radius=F(info['radius'])
    spec=setup(radius)
    assert spec==json.loads(LOCAL.read_text()) and spec['model']==info['model']
    spec=dict(spec,exterior=OUTER.name,central_manifest=LOCAL.name)
    if design:
        WHOLE.write_text(json.dumps(spec,indent=2)+'\n')
        report=Path('REPORT_CODEX6.md')
        if not report.exists() or '](certificate6_R.json)' not in report.read_text():
            with report.open('a') as out:
                out.write('\n**Right window closed.** The strict exterior and the certified central square cover the whole chamber for 12 < S ≤ 1201/100. [Manifest](certificate6_R.json)\n')
    else:
        assert spec==json.loads(WHOLE.read_text())
    print('Assembled both exact right-hand pieces for 12 < S <= 1201/100',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    mode=p.add_mutually_exclusive_group()
    for flag in ('design','design-core','replay-core','replay-exterior','verify-assembly'):
        mode.add_argument('--'+flag,action='store_true')
    p.add_argument('--radius',type=F,default=F(1,1024))
    a=p.parse_args()
    if a.design_core:
        core(True,a.radius)
        assemble(True)
    elif a.design:assemble(True)
    elif a.verify_assembly:assemble(False)
    elif a.replay_core:core(False,F(json.loads(LOCAL.read_text())['radius']))
    else:
        info=json.loads(OUTER.read_text());radius=F(info['radius'])
        assert setup(radius)['model']==info['model']
        right_outer6.run(False,radius)
        if not a.replay_exterior:
            core(False,radius)
            assemble(False)
            print('EXACT full-chamber strict right window 12 < S <= 1201/100',flush=True)
