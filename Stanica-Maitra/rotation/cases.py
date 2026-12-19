"""Partition the remaining quartic search by the projection in invariant14.md.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from invariant14 import S, Q, C, D, PROJ, bits, orbit, project, admissible
from basis import transform

units = (1, 3, 5, 9, 11, 13)
labels = Q+C+D
def permute(z, u):
    return sum(1 << labels.index(orbit(sum(1 << (i*u % 7) for i in bits(labels[j])),7)[0])
               for j in bits(z))

def main():
    good = {z for z in range(8192) if admissible(z)}
    assert len(good) == 320
    # Check equivariance on every orbit bit.
    for i,k in enumerate(S):
        for u in units:
            j = S.index(orbit(transform(k,u,0))[0])
            assert permute(PROJ[i],u) == PROJ[j]
    pivots = [PROJ.index(1 << j) for j in range(13)]
    free = [i for i in range(73) if i not in pivots]
    assert len(free)==60
    print('Orbit labels for the 13 dependent bits:',*[S[i] for i in pivots])
    print('Orbit labels for the 60 free bits:',*[S[i] for i in free])
    print('Q C D  orbit-size')
    seen=set()
    count=0
    for z in sorted(good):
        if z in seen:
            continue
        path={permute(z,u) for u in units}
        assert path<=good and not (path&seen)
        print(z&7,(z>>3)&31,(z>>8)&31,' ',len(path))
        seen |= path
        count+=1
        # A zero choice on all free bits lifts to the indicated projection.
        assert project(sum(1<<pivots[j] for j in bits(z)))==z
    assert seen==good
    print('Representative cases:',count)

if __name__=='__main__':
    main()
