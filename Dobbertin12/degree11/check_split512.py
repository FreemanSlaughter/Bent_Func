"""Degree nine, weight 512, cubic part with a linear factor."""
import numpy as np
from check_planes448 import table
from check_cubicfactor import budget, low, zeroes


def caps():
    c,z = 2*np.arange(171)[:,None], np.arange(81)
    shapes = []
    for i in range(6):
        for j in range(i+1):
            if not i-j<=2<=i+j:
                continue
            for meet in range(1+int(i==j==4)):
                p, r = budget(i,j,meet)
                if p*225+8*36 > 8*r:
                    continue
                assert (8*r-p*225)//6 <= 340
                # Minimum over all rank drops, independently on each plane.
                tests=[]
                for a in range(max(0,i-1),min(4,i)+1):
                    for b in range(max(0,j-1),min(4,j)+1):
                        tests.append(table((a,a,b,b))[:171])
                B = 3*np.minimum.reduce(tests)
                d0 = 225+(3*B+3)//4
                d0 += d0%2
                if ((p*d0+6*c+8*z<=8*r)&(c>=48)&(c%4==0)).any():
                    shapes.append((i,j,meet))
    assert shapes==[(4,4,0)]
    print('Half-ranks and support intersection flag',shapes)


def refine():
    tables=[table(t) for t in ((3,3,3,3),(3,3,4,4),(4,4,4,4))]
    for s in (1,2):
        rows=[]
        for d in range(0,341,4):
            for e in range(d,341-d,4):
                c=d+e
                if not low(d) or not low(e) or 512*c-d*e<512*120:
                    continue
                for z in range(zeroes(4,d)+zeroes(4,e),81):
                    cuts=[int(t[c//2,z]) for t in tables]
                    a,high=min(cuts),min(cuts[1:])
                    b=3*a if s==2 else 2*a+high
                    upper=(480-225-z)*4//3-c
                    if s==2:
                        upper=min(upper,(8408-27*c-36*z)//30)
                    if b>upper:
                        continue
                    eta=2*(480-225-z)-3*(b+c)//2
                    if 56*eta>=1536-3*c-4*z:
                        rows.append((c,upper))
        bounds=(min(c for c,b in rows),max(b for c,b in rows))
        print('Common radical dimension',s,'minimum c and maximum b',bounds)
        assert bounds==((256,84) if s==1 else (256,49))


if __name__=='__main__':
    caps()
    refine()
