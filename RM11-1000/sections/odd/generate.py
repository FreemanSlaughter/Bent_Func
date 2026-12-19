"""Optional regeneration of the separating vectors. The checker only uses integers."""
from odd import *
import numpy as np
from scipy.optimize import linprog
from math import lcm
def certificate(cols,rhs):
    res=linprog([0]*13,A_ub=np.array(cols+[[-x for x in rhs]]),
                b_ub=[0]*len(cols)+[-1],bounds=(None,None))
    if not res.success:return []
    v=[Fraction(float(x)).limit_denominator(10000000) for x in res.x]
    den=lcm(*(x.denominator for x in v))
    z=[int(x*den) for x in v]
    assert sum(a*b for a,b in zip(z,rhs))>0
    assert all(sum(a*b for a,b in zip(z,c))<=0 for c in cols)
    return z
if __name__=='__main__':
    st=Counter()
    with open('separators.txt','w') as file:
        for case in cases(st):
            labels,cols,rhs=system(*case)
            z=certificate(cols,rhs)
            print(*z,file=file)
            if not z:
                print(case,len(labels))
                st['survive']+=1
    print(st)
