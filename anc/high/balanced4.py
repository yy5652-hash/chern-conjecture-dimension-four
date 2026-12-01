"""Independent entry points for the distributed Cartan correction."""
import argparse
from pathlib import Path
import cartan4 as P
import schur4 as S
import away4 as A
import radius4 as R


def select():
    P.ART=Path('cartan4_balanced.json')
    S.ART=Path('cartan4_balanced_schur.json')
    A.ART=Path('cartan4_balanced_obstruction.json')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['fit','fiber','schur-fit','schur','radius','screen','obstruction'])
    arg=p.parse_args().step
    select()
    if arg=='fit':P.design(balanced=True)
    elif arg=='fiber':P.replay()
    elif arg in ('schur-fit','schur'):S.main(arg=='schur-fit')
    elif arg=='radius':R.main()
    elif arg=='screen':A.main(False)
    else:A.main(True)
