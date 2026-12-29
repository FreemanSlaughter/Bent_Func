"""Verify the two subspace exclusions for the six-coordinate result.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Python 3.10+ and g++ with OpenMP. Set OMP_NUM_THREADS to choose the thread count.
"""
from itertools import combinations
from functools import reduce
from operator import and_
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from orbit import coordinates, moment, products, V
from quadratic14 import F
from classify import main as classify_six


def four_forms(X, Y):
    # Coordinate of a four-form dual to a degree-ten product.
    tests = products(Y, 5)
    for i,j,k in combinations(range(14),3):
        v = X[i] & X[j] & X[k]
        yield ' '.join(map(str,[i,j,k]+[moment(v & w,X) for w in tests]))


def six_forms(X, Y):
    # Each bit of the coefficient encodes one of 20 degree-six products.
    tests = products(Y, 3)
    for J in combinations(range(14),6):
        m = sum(1 << i for i in J)
        complement = reduce(and_,(X[i] for i in range(14) if i not in J))
        yield f'{m} {moment(complement,tests)}'


def main():
    classify_six()
    X = coordinates(V,14)
    Y = coordinates([F(i) for i in V],6)
    with TemporaryDirectory() as d:
        for source, data in [('seven_check.cpp',None), ('linked.cpp',four_forms), ('eightspace.cpp',six_forms)]:
            exe = str(Path(d)/'check')
            run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-Wall','-Wextra',
                 str(Path(__file__).with_name(source)),'-o',exe],check=True)
            payload = '\n'.join(data(X,Y))+'\n' if data else ''
            result = run([exe], input=payload, text=True, capture_output=True, check=True)
            print(result.stdout,end='',flush=True)


if __name__=='__main__':
    main()
