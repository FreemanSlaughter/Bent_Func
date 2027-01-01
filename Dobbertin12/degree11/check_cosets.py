"""Four-point projection after the cubicfactor.py comparison."""
from collections import Counter
from check_cubicfactor import light, check

def cross(a,d,e):
    if light(a,d):
        return 3*d
    if light(a,e):
        if d<128 or (d==128 and e==0):
            return d
        return d-128
    return 0

def run():
    counts=Counter()
    for w,meet,s,a,d,e,z in check():
        assert max(d,e)<256
        assert not meet
        twice=2*(480-1-7*w//16-z)-3*(a+d+e)//2
        lower=1536-3*(d+e)-4*z+cross(a,d,e)+cross(a,e,d)
        if 56*twice>=lower:
            counts[w,s]+=1
    print('Rows after projection',sorted(counts.items()))
    assert set(counts)=={(384,1),(384,2)}
    assert counts=={(384,1):236,(384,2):30}

if __name__=='__main__':
    run()
