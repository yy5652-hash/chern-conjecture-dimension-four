"""Replay the assembled one-sided certificate from its endpoint and residual."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import check_exact
import balanced4
import cartan4
import both5
import local6
import transfer6

def manifest(far):
    return dict(side='L',S=[str(far),'12'],closed=[True,False],
                endpoint='cartan4_balanced.json',exterior='transfer6_exterior_L.json',
                central='transfer6_core_L.json',bounds='cartan6_local_bounds.json')

def run(fast):
    d=json.loads(Path('certificate6_L.json').read_text())
    far=F(d['S'][0])
    assert d==manifest(far) and far<=F(2876401,239875) and far>4
    if not fast:
        balanced4.select()
        cartan4.replay()
        both5.main()
    assert local6.bounds()==json.loads(local6.PATH.read_text())
    transfer6.exterior('L',far,False)
    transfer6.exterior('L',far,False,True)
    print('ALL left residual pieces certified for S in ['+str(far)+',12)',flush=True)
    if fast:print('Uses the separately verified Task 5 endpoint.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--previously-verified-endpoint',action='store_true')
    run(p.parse_args().previously_verified_endpoint)
