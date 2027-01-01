"""Generate exact lower bounds for check_cubic1024.cpp on standard output."""
from itertools import product
from functools import lru_cache
def sign(x):return 1-2*(x%2)
def f(m,v):return int(m>=4 and v==0)^((m&v).bit_count()%2)
@lru_cache(None)
def active(m):
 out=[]
 for g in product([18,10,2,-6,-14],repeat=4):
  p=(sum(g)//8+1)%2
  vals=[sum(x*sign(f(m^i,v)) for v,x in enumerate(g))//4 for i in range(4)]
  out.append((vals,p,sum(324-x*x for x in g)//8))
 return out
@lru_cache(None)
def inactive(m,c):
 out=[]
 for x in product(*[[-12,-4,4,12] if f(m,v)^c else [-16,-8,0,8,16] for v in range(4)]):
  vals=[sum(a*sign(f(i,v)) for v,a in enumerate(x))//4 for i in range(4)]
  out.append((vals,sum(256-a*a for a in x)//8))
 return out
def price(v):
 v0,v1,v2=v[:3]
 c=v[3:]
 vals=[10**9]*4
 for q,m,p,z,d in product(range(2),repeat=5):
  if not q and p:continue
  if q and z!=int(not m and (p^1^d)):continue
  a={};b={}
  for xx,j,C in active(m+q*4):
   if j!=p:continue
   s=sign(p^1 if q else z^m^d)
   w=xx[0]*s
   cost=1600*C+16*s*sum(x*(c[2*i+q]+sign(d)*c[8+2*i+q]+sign(m)*c[16+2*i+q]+sign(m^d)*c[24+2*i+q]) for i,x in enumerate(xx))
   a[w]=min(a.get(w,10**9),cost)
  for yy,C in inactive(m+4*(1-q), p^1^d if q else z^m):
   w=yy[0]
   cost=1600*C+16*sum(y*(c[2*i+1-q]+sign(d)*c[8+2*i+1-q]) for i,y in enumerate(yy))
   b[w]=min(b.get(w,10**9),cost)
  score=16*(v0*q*z+v1*q*p+v2*(1-q)*z)+min(a[x]+b[y]+100*(x-y)**2 for x in a for y in b if (x+y)%4==3)
  vals[q*2+m]=min(vals[q*2+m],score)
 r,s=(sum(max(abs(c[i]),abs(c[i+1])) for i in range(o,o+16,2)) for o in [0,16])
 return (*vals,-16*v0,-16*v1,-16*v2,r*16*256,s*16*128)

def cells():
 out={}
 for q,m,z in product(range(2),repeat=3):
  for v,p,cost in active(m+4*q):
   for w,extra in inactive(m+4*(1-q),z):
    a,b=(v[0],w[0]) if q else (w[0],v[0])
    if (a+b)%4==1:a,b=-a,-b
    assert (a+b)%4==3
    key=q,m,a,b,p,z if not(q and m) else 0
    # Inactive q0 cell has weight three if A+ν=1.
    if not q:key=q,m,a,b,p,z^m
    out[key]=min(out.get(key,10**8),cost+extra)
 return out

def low(data,row):
 a0,b0,L,M,N,O,P,R,D,unused,W,E=row
 assert min(row)>=0 and b0==25 and unused==0
 lows=[10**9]*4
 for (q,m,a,b,p,z),cost in data.items():
  h=1600*cost+4*a0*((a+b)**2-256)+4*b0*(a-b)**2
  h+=8*(L*(a+b-1)+M*(a-b-1)-N*(a+b+1)-O*(a-b+1))
  r=int(a%4==3)
  if not q:assert r==p^m
  h-=16*(P*p+R*z+E*(r==m) if q else D*z+W*p)
  lows[q*2+m]=min(lows[q*2+m],h)
 return (*lows,16*P,16*R,16*D,16*W,16*E)

# Coefficients in hundredths. These serve only as inputs to the inequalities.
rows='''
10 25 0 0 3 8 2432 5227 2800 0 2309 196
9 25 1 0 0 0 2569 5517 2800 0 2350 0
0 25 0 0 3 0 2750 0 2750 0 2794 0
4 25 0 0 2 0 2700 0 2700 0 2550 50
11 25 0 0 13 31 2157 3271 2684 0 2231 1928
0 25 0 0 3 0 2750 0 2800 0 0 0
0 25 0 0 3 0 2750 0 2800 0 2650 0
11 25 0 0 44 64 1644 3589 2789 0 2278 1044
10 25 0 0 0 0 2523 3200 2800 0 2319 2296
7 25 0 0 1 0 2667 0 2800 0 2456 83
11 25 0 0 13 31 2157 4727 2684 0 0 472
7 25 0 0 1 0 2667 0 2667 0 2456 83
0 25 0 0 3 0 2750 0 2750 0 2650 0
0 25 0 0 3 0 2750 0 2800 0 2794 0
10 25 0 0 0 0 2523 0 2523 0 2319 104
10 25 0 0 0 0 2523 0 2800 0 0 104
11 25 0 0 13 31 2157 0 2157 0 2231 472
4 25 0 0 1 0 2713 5526 2726 0 2576 37
10 25 0 0 0 0 2523 0 2800 0 2319 104
10 25 0 0 28 70 1881 4114 2800 0 2289 792
11 25 0 0 13 31 2157 5199 2684 0 2231 0
10 25 0 0 0 0 2523 0 2800 0 0 0
11 25 0 0 13 31 2157 3271 2684 0 0 1928
10 25 0 0 0 0 2523 0 2800 0 2319 0
10 25 0 0 0 0 2523 0 2800 0 2319 2296
0 25 0 0 3 0 2750 5588 2800 0 2650 0
0 25 0 0 67 7 1480 3370 2800 0 0 1185
4 25 0 0 2 0 2700 3200 2700 0 2550 2350
2 25 0 0 72 9 1578 3308 2402 0 2234 1146
0 25 0 0 25 0 2400 0 2400 0 2250 350
3 25 0 0 19 65 2432 4736 2456 0 2176 432
0 25 0 0 68 8 1480 3370 2765 0 2600 1185
7 25 0 0 1 0 2667 5433 2800 0 2456 83
0 25 0 0 50 25 1900 0 1900 0 2100 800
4 25 0 0 2 0 2697 5494 2694 0 2544 53
4 25 0 0 2 0 2696 5546 2696 0 2546 0
2 25 0 0 71 9 1585 0 2768 0 2600 1153
0 25 0 0 15 0 2560 5410 2420 0 2270 0
4 25 0 0 2 0 2700 5550 2700 0 0 0
0 25 0 0 50 25 1900 4000 2800 0 2600 800
6 25 0 0 1 11 2698 0 2698 0 2372 74
2 25 0 0 71 9 1585 3319 2768 0 2600 1153
3 25 0 0 72 0 1600 0 2467 0 2317 1150
0 25 0 0 15 0 2560 5220 2420 0 0 190
0 25 0 0 6 0 2700 5550 2700 0 0 0
0 25 0 0 25 0 2400 4900 2800 0 2650 350
0 25 0 0 6 0 2700 0 2700 0 2550 50
0 25 0 0 6 0 2700 0 2700 0 0 0
0 25 0 0 50 25 1900 4800 2800 0 0 0
7 25 1 0 0 5 2650 5532 2800 0 0 0
0 25 0 0 75 0 1300 4450 2800 0 0 0
3 25 0 0 19 65 2432 0 2456 0 0 432
2 25 0 0 71 9 1585 0 1585 0 2216 1153
0 25 0 0 50 25 1900 0 2800 0 2600 800
0 25 0 0 25 0 2400 4900 2400 0 0 350
0 25 0 0 25 0 2400 0 2400 0 0 0
0 25 0 0 15 0 2560 5410 2420 0 0 0
0 25 0 0 50 25 1900 4000 2300 0 0 800
2 25 0 0 71 9 1585 0 2383 0 2216 1153
0 25 0 0 67 0 0 0 2716 0 2666 1192
0 25 0 0 68 8 1480 0 1480 0 2665 1185
8 25 0 0 58 42 1733 0 2733 0 2500 1100
3 25 0 0 18 59 2468 0 2468 0 0 0
3 25 0 0 19 65 2432 0 2432 0 0 432
0 25 0 0 50 25 1900 0 1900 0 0 1500
3 25 0 0 19 65 2432 5168 2456 0 0 0
10 25 0 0 0 0 2523 5496 2800 0 0 0
2 25 0 0 72 9 0 0 2402 0 2234 1146
2 25 0 0 72 9 0 0 0 0 2234 1146
7 25 1 0 0 5 2650 0 2800 0 0 0
0 25 0 0 75 0 1300 3400 2800 0 0 1050
6 25 0 0 1 11 2698 0 2698 0 0 74
0 25 0 0 50 25 1900 0 1900 0 2700 800
8 25 0 0 58 42 1733 3400 2733 0 2500 1100
0 25 0 0 68 8 1480 3370 2700 0 2665 1185
'''.strip().splitlines()
if __name__=='__main__':
 # For a scalar M and H in its polar span.
 print(*price([0, -1729, 0, -13, 13, 0, 0, 0, 17, 0, 17, 50, 50, 0, -20, 0, -28, 0, -28, 0, 0, -11, 11, 0, 0, 0, 0, 0, 0, 69, -69, 0, 0, 0, 0]))
 data=cells()
 for row in rows:print(*low(data,list(map(int,row.split()))))
