"""Weight separation using transverse sections. See gap540.md."""
from check_bal10 import definitions, wh
from check_r10pairs import forms, gram, mul, Q, sq, hr
import numpy as np
from itertools import product

def check():
    h = sq(Q)
    floors = [min(gram(tuple(sorted(mul(h,p))))
                  for p in forms() if hr(p)==k) for k in (4,5)]
    assert floors == [40,50]
    print("Level weight floors for rank 8 and 10", *floors)
    for t in (464, 520):
        H = wh(1 - 2*definitions(t)[0])
        count = 0
        for i in range(1,1024):
            j = np.arange(i+1,1024)
            j = j[(i^j)>j]
            for a,b in product([1,-1],repeat=2):
                count += len(j)
                u = (H[0]+a*H[i]+b*H[j]+a*b*H[j^i])//4
                for diff in (536-t,540-t):
                    J=j[u==diff]
                    if len(J)==0:
                        continue
                    # Every affine change of transverse section still has
                    # weight at least t/2 in the case under consideration.
                    for x in range(1,1024):
                        J=J[abs(H[x]+a*H[x^i]+b*H[x^J]+a*b*H[x^i^J])<=4*diff]
                        if len(J)==0:
                            break
                    assert len(J)==0
        assert count==697004
        print("Transverse weight",t//2,"flats checked",count,"surviving 0")
if __name__=="__main__":
    check()
