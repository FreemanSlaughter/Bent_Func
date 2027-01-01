"""Integer dual comparisons for the balanced triple. No external dependencies."""
from fractions import Fraction as Q

def make_table(m):
    states = {(0, 0, 0)}
    for v in range(8):
        eps = (-1)**((v == 0) + (m*(v & 1)))
        states = {(x+eps*h, z+eps*h*(-1)**(v&1), d+324-h*h)
                  for x,z,d in states for h in (18,10,2,-6,-14)}
    rows = {}
    for x,z,d in states:
        assert x % 8 == 4
        sign = 1 if x % 16 == 12 else -1
        key = (sign*x, sign*z)
        rows[key] = min(d, rows.get(key, d))
    return [(x,z,d) for (x,z),d in rows.items()]

tables = [make_table(i) for i in range(2)]

def line(c, e, k):
    # Coefficients multiplied by 1000
    def intercept(m):
        return Q(min(8000*d+8*c*x+e*x*x+8*k*(x-z)*(-1)**m
                     for x,z,d in tables[m]),64000)
    return intercept(0), intercept(1), Q(9*c+192*e,4000), Q(k,1000)

lines = [line(*a) for a in [(0,0,0),(1121,192,0),(944,133,0),
                            (0,0,778),(0,113,696)]]
lines.extend([(y,x,d+16*Q(e,1000),k) for (x,y,d,k),e in zip(lines[:],[0,192,133,0,113])])
for i,j in enumerate((14,Q(31,2),16,17,Q(35,2))):
    margins=[]
    for w in (32-(32>>i),32,32+(32>>i)):
        for b in range(abs(3-i),min(4,3+i)+1):
            for u in (0,32>>b,-(32>>b)):
                if u and i+b==3 and w !=32: continue
                n,q=Q(w-u,2),Q(w+u,2)
                if not 0<=n<=32 or not 0<=q<=32:continue
                t=Q((1<<i)+(1<<b),2)
                a = max((x*(32-q)+y*q)/64 - d - k*t for x,y,d,k in lines)
                excess = Q(7,4)*(j+4+n/4+Q(1,4))+a+Q(1,8)-41
                assert excess>0,(i,w,b,n,q,j,t,a,excess)
                margins.append(excess)
    print('Half-rank',i,'smallest excess',min(margins))
