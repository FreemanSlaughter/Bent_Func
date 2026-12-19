"""Generate the exact 14-variable problem for a single representative case.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path
from cases import permute, units
from invariant14 import S, PROJ, admissible
from rotation14 import SEEDS, combine, emit, xor_forms, congruences
from basis import transform
from rotation14 import LABEL

def generate(z, path):
    assert SEEDS == S
    pivots = [PROJ.index(1<<j) for j in range(13)]
    def symbol(i):
        return f'a{S[i]}'
    def word(perm):
        return combine('concat',[f'(ite {symbol(k)} #b1 #b0)' for k in perm])
    with TemporaryDirectory() as d:
        tmp=Path(d)/'base.smt2'
        emit(tmp, xor_forms(), list(congruences()))
        with tmp.open() as src, open(path,'w') as dst:
            for line in src:
                if line.startswith('(declare-fun'):
                    if S.index(int(line.split()[1][1:])) not in pivots:
                        dst.write(line)
                elif line.startswith('(assert (xor'):
                    # The first XOR tests short-orbit parity and follows the declarations.
                    for j,k in enumerate(pivots):
                        expressions=[symbol(i) for i in range(73)
                                     if i!=k and PROJ[i]==1<<j]
                        if (z>>j)&1:
                            expressions.append('true')
                        expr=combine('xor',expressions) if expressions else 'false'
                        print(f'(define-fun {symbol(k)} () Bool {expr})',file=dst)
                    # Each multiplier fixing this projection permutes candidates in it.
                    # By normalizer.md no actual solution can be fixed by a nonidentity unit.
                    w=word(range(73))
                    for u in units[1:]:
                        if permute(z,u)==z:
                            moving=word([S.index(LABEL[transform(k,u,0)]) for k in S])
                            print(f'(assert (bvult {w} {moving}))',file=dst)
                    dst.write(line)
                else:
                    dst.write(line)

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('Q',type=int,choices=range(8))
    p.add_argument('C',type=int,choices=range(32))
    p.add_argument('D',type=int,choices=range(32))
    p.add_argument('path')
    a=p.parse_args()
    z=a.Q+(a.C<<3)+(a.D<<8)
    if not admissible(z) or z!=min(permute(z,u) for u in units):
        p.error('Choose one of the 72 rows of cases.txt.')
    generate(z,a.path)
