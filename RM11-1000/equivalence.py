"""Linear and extended-affine classification inside the mode 18 catalog."""
from collections import Counter
from itertools import product
from pathlib import Path
from verify_catalog import truth

REPS = [(1960,102583039),(694,245250177)]

def change(x,t,k):
    u,v,w,s = x&7,(x>>3)&7,(x>>6)&7,x>>9
    if t:
        u,v,s = v,u,[0,1,3,2][s]
    for _ in range(k):
        s = [0,2,3,1][s]
    return u+8*v+64*w+512*s

def main():
    if not __debug__:
        raise SystemExit('Enable assertions')
    root = Path(__file__).resolve().parent
    catalog = {}
    for line in (root/'catalog.txt').read_text().splitlines():
        if line.startswith('sign '):
            _,t,_,a,b = line.split()
            assert t=='-1'
            pair = int(a),int(b)
            catalog[tuple(truth(*pair))] = pair
    assert len(catalog)==12
    remaining = set(catalog)
    original = int((root/'word1000.hex').read_text(),16)
    for index,pair in enumerate(REPS):
        F = truth(*pair)
        ac = Counter(abs(sum(f*F[x^h] for x,f in enumerate(F)))
                     for h in range(1,2048))
        assert ac[0]==(738,696)[index]
        print('Representative',pair,'absolute autocorrelation',sorted(ac.items()))
        for t,k in product(range(2),range(3)):
            G = tuple(F[change(x,t,k)] for x in range(2048))
            assert G in remaining
            remaining.remove(G)
            print(t,k,catalog[G])
            if sum((v==-1)<<x for x,v in enumerate(G))==original:
                assert index==1
                print('word1000.hex')
    assert not remaining

if __name__=='__main__':
    main()
