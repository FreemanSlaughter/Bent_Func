"""Weights and affine separation of the five degree-nine residue words at 624."""
import numpy as np
from itertools import combinations_with_replacement
from check_planes448 import wh

def words():
    z,u,a,b,c,d,e,f,g,h,i = np.arange(2048) >> np.arange(11)[:,None] & 1
    P=a*b
    yield z*P ^ u*(c*d ^ e*f ^ g*h) ^ z*u
    yield z*P ^ u*(P ^ c*d ^ e*f ^ g*h) ^ z*u*i
    yield z*P ^ u*(a*c ^ b*d ^ e*f ^ g*h) ^ z*u*i
    yield z*(P ^ c*d) ^ u*(e*f ^ g*h)
    yield (1-a)*(1-b)*(1-c) ^ (1-d)*(1-e)*(1-f) ^ u*(g*h ^ (1-a)*(1-d))

def main():
    weights = {256:set(range(5)),512:{0}}
    for t in range(1,5):
        for sign in (-1,1):
            weights[256+sign*(256>>t)]={t}
    candidates = set()
    for s in combinations_with_replacement(sorted(weights),3):
        if sum(s)!=624 or min(s)>=256:continue
        from itertools import product
        for r in product(*(weights[a] for a in s)):
            if 2*max(r)<=sum(r):candidates.add((s,r))
    print('Quadratic sections',sorted(candidates))

    assert len(candidates)==4
    hist = set()
    for name,T,m in zip('ABCDE',words(),[128]*3+[192,224]):
        assert T.sum()==624
        W=abs(wh(1-2*T)[1:])
        assert W.max()==1248-4*m
        row=tuple((int(a),int((W==a).sum())) for a in np.unique(W))
        hist.add(row)
        print(name,m,row)
    assert len(hist)==5

if __name__=='__main__':
    main()
