"""Necessary profile check for a cubic J with an affine factor and weight >512.
Exact standard-library integer arithmetic. Run with assertions enabled.
"""
from itertools import product, combinations_with_replacement
from functools import lru_cache
W = (0,0,64,128,184,232)

def rows():
    # (frequency magnitude,multiplicity), minimum h_i, twice the quartic bound.
    for k in range(1,6):
        amp = 1024 >> k
        yield ((amp,3*4**(k-1)),), max(0,128-(512>>k)), 2*W[k]
        if k<5:
            yield ((amp,4**k//2),(amp//2,4**k)),128-(256>>k),2*W[k]
        yield ((3*amp//2,4**(k-1)),(amp//2,3*4**(k-1))),128-(256>>k),W[k-1]+W[k]

@lru_cache(None)
def excess(F,G,t):
    # For any potential p on row magnitudes, choose a matching column upper bound.
    best=1<<50
    F=F+((0,1024-sum(c for a,c in F)),)
    G=G+((0,1024-sum(c for a,c in G)),)
    for P in product(*(range(0,2*a+1,16) for a,c in F)):
        A=sum(p*c for p,(a,c) in zip(P,F))
        B=sum(d*max(max(0,a+b-t)+max(0,abs(a-b)-t)-p
                    for p,(a,c) in zip(P,F)) for b,d in G)
        best=min(best,A+B)
    return best

def possible(pair,w=528,min_a=0):
    (F,h,H),(G,g,I)=pair
    thresholds=[(t,excess(F,G,t)) for t in (0,16,32,48)]
    for b in range(384):
        a=0
        for mass,twice in [(h,H),(g,I)]:
            # ceil((twice/2-b)/(1-b/512) - mass/2).
            a+=max(0,-((256*(2*b-twice))//(512-b))-mass//2)
        a=max(a,min_a)
        d0=7*(h+g)+12*a+16
        d1=7*w+12*b
        if all(256*(d0+d1+256)<=32*E+t*(32640+d1)
               for t,E in thresholds):
            return True
    return False

def main():
    types=list(rows())
    for F,h,H in types:
        assert sum(s*s*c for s,c in F)==1024*768 and h%2==0
    remaining=[p for p in combinations_with_replacement(types,2) if possible(p)]
    M=(((64,128),(32,256)),112,368)
    assert remaining==[(M,M)]
    for w,a in ((528,84),(544,72),(576,48),(640,0)):
        assert not possible((M,M),w,a)
    print("105 pairs checked, only the double mixed profile survives before the final weight test.")
if __name__=='__main__':
    main()
