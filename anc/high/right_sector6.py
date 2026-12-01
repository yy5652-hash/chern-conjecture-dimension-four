"""Radial endpoint sectors for the separately repaired right global vector."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import right6
import sector5 as S
import cover5 as V
import radius4 as R

def setup():
    right6.select()
    right6.SOURCE=Path(json.loads(right6.P.ART.read_text())['seed'])

def source(track=False):
    setup()
    cols=S.N.project(R.full_model(with_free=True))
    # Use the original small coefficient scale on all right-side chamber
    # pieces. Corrective multipliers in these coordinates are unscaled.
    for key in cols[0]:cols[0][key]*=S.C.fq(F(1,right6.SCALE))
    if track:
        for i in range(10):cols[1+i][S.ROWS+i,0]=R.unit
    return S.regularize(cols)

def run(radius,design,prepare=False):
    S.WIDTH=radius
    V.check_basis()
    cols=source()
    if design:
        data=right6.P.ART.read_bytes()+right6.schur4.ART.read_bytes()+right6.SOURCE.read_bytes()
        prefix=sha256(data+str(radius).encode()).hexdigest()
        stage=Path('cache')/('right6_sector_'+prefix)
        if prepare:stage.mkdir(parents=True,exist_ok=True)
    for sector in range(4):
        p=Path(f'cartan6_right_sector{sector}.json')
        model=S.coefficients(cols,sector)
        if design:
            saved=stage/p.name
            if prepare:p=saved.with_suffix('.building')
            elif saved.exists():
                V.run(model,sector,False,path=saved)
                p.write_bytes(saved.read_bytes())
                continue
        if design:
            # Keep the six polynomial Taylor weights themselves whenever
            # they already certify this whole radial and angular rectangle.
            zero=[0]*(model.nf-1)
            a,e=model.polynomial(zero)
            if V.certify(V.UNIT,V.UNIT,[(V.fmpz_mat(a.tolist()),e)]*4):
                ws={V.ratpt(V.UNIT[i],V.UNIT[j]):zero for i,j in V.CORNERS}
                data=dict(sector=sector,radius=str(radius),domain=list(map(str,V.UNIT+V.UNIT)),tree=1,w=ws)
                p.write_text(json.dumps(data,separators=(',',':'))+'\n')
                if prepare:p.replace(saved)
                print('EXACT whole polynomial endpoint sector',sector,flush=True)
                continue
        V.run(model,sector,design,path=p)
        if prepare:p.replace(saved)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--design',action='store_true')
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--radius',type=F,default=F(1,256))
    a=p.parse_args();run(a.radius,a.design or a.prepare,a.prepare)
