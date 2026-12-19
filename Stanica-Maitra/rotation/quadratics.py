"""Count the homogeneous rotation-symmetric bent quadratics in 14 variables.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Cross-check the circulant criterion against all 128 direct Walsh spectra.
Bit j-1 of a mask selects cyclic distance j, with j from 1 through 7.
"""
from collections import Counter

def walsh(signs):
    w=signs[:]
    for i in range(14):
        step=1<<i
        for j in range(0,len(w),2*step):
            for k in range(j,j+step):
                w[k],w[k+step]=w[k]+w[k+step],w[k]-w[k+step]
    return w

def main():
    edges=[[(1<<i)|(1<<((i+d)%14)) for i in range(7 if d==7 else 14)] for d in range(1,8)]
    values=[sum((sum((e&x)==e for e in group)%2)<<j for j,group in enumerate(edges))
            for x in range(1<<14)]
    counts=Counter()
    for mask in range(128):
        a=[(mask>>i)&1 for i in range(7)]
        differences=tuple(a[i]^a[5-i] for i in range(3))
        criterion=a[6]==1 and differences!=(1,1,1)
        signs=[1-2*((v&mask).bit_count()%2) for v in values]
        bent=all(abs(w)==128 for w in walsh(signs))
        assert criterion==bent
        if bent:counts[differences]+=1
    assert len(counts)==7 and set(counts.values())=={8}
    print('Quadratic coefficient masks checked',128)
    print('Bent quadratics by paired distances',sorted(counts.items()))
    print('Total',sum(counts.values()))

if __name__=='__main__':main()
