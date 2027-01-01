from itertools import combinations,product
from collections import Counter
def span(b):
 h=[0]
 for x in b:h+=[a^x for a in h]
 return h
def spaces(n,d):
 if d==0:yield ();return
 for b in spaces(n,d-1):
  s=span(b)
  for a in range(max(s)+1,1<<n):
   if a==min(a^x for x in s):yield (*b,a)
def aff(n,d):
 for b in spaces(n,d):
  s=span(b)
  for x in range(1<<n):
   if x==min(x^v for v in s):yield [x^a for a in s]
def rank4(m):
 return sum((m>>a&1)*(m>>(5-a)&1) for a in range(3))%2
def typ(m,R=32):
 k=(rank4(m),rank4(m^R))
 return "0" if not m else 'ABC'[sum(k)]
from fractions import Fraction as Q
from math import isqrt
def root(n):
    return Q(isqrt(10**12*n)+1,10**6)

# Verify coarse profile filter on all parallel translates.
profiles=set()
for d in range(6):
 for b in spaces(5,d):
  s=span(b)
  types={''.join(sorted(typ(x^v) for v in s)) for x in range(32)}
  r=len(s)
  for j,f in product(types,repeat=2):
   J=Q(4*sum({'0':2,'A':4,'B':5,'C':6}[k] for k in j),r)
   A,B,C=[64*f.count(t)//r for t in '0BC']
   Z=min(A,A//2+4)
   F=8-Q(Z,8)+Q(min(B+2*C,64-B),16)
   if 7*(J+F)/4<Q(327,8):
    profiles.add((j,f))
print('Balanced rank-two factor, parallel type profiles',sorted(profiles))
assert profiles==set([('0','0'),('0','A'),('0','B'),('0','C'),('0A','0A'),
 ('0A','AA'),('0A','BB'),('0AAA','0AAA'),('0AAA','BBBB'),('0B','0B'),
 ('A','0'),('AA','0A')])

# 0A and 0A. The inactive counts are 12,16,20.
def zerocharge(m):
    return max(0,Q(m,4)-root(m))
for z in (12,16,20):
 for j in [Q(33,2),17]:
  for h in range(21): # inactive rank-zero failures
   for a in range(53): # inactive rank-two failures
    active=32+z
    bad=3*a+(12 if z>=16 else 0)
    if z==20 and h<=1:
     # A nonzero affine vector has at least four, six, six
     # inactive ones on the three rank-two classes.
     bad=3*a
    m=max(0,active-bad)
    energy=Q(7,4)*(j+8-Q(z,8)+Q(h,4)+Q(a,8))+zerocharge(m)
    assert energy>Q(327,8)
print('0A active comparisons passed')

for D in (-4,4):
    def coeff(i,k):
        wt=32-(32>>i)
        p=32>>k
        return wt+D-p, Q(wt,2)-max(Q(0),Q(6*(D+p)-wt,14))
    bounds=[coeff(i,k) for i in range(1,4) for k in range(1,4) if i+k>=3]
    m,e=map(min,zip(*bounds))
    mP,eP=coeff(3,0)
    f0=max(0,4-D)
    g0=max(Q(0),Q(6*(D+4)-32,14))
    need=4*((Q(327,8)+Q(8,3))*4/7-8-3*Q(32-D,8)-5*Q(32+D,56))
    remain=set()
    for r in range(5):
     for t in range(max(0,r-2),min(2,r)+1):
      for p in (0,1,2):
       if (p==1 and t==r) or (p==2 and not t):continue
       a=Q(2*((2**r-1)*m-(m-mP)*(p>0)-f0),2**r)
       b=Q(2*((2**t-1)*e-(e-eP)*(p==2)-g0),2**t)
       if a+b+Q(f0,8)+Q(g0,2)<=need:remain.add((r,t,p))
    print('Constant zero classes, Z',32+D,'residue',sorted(remain))
    if D==-4: remain.discard((2,0,0))
    assert remain=={(0,0,0),(1,0,0),(1,0,1),(1,1,2),(2,0,1),(2,1,2)}

# Enumerate all affine functions and all scalar quadratics of polar rank two.
v=[sum((x>>i&1)<<x for x in range(32)) for i in range(5)]
allbits=(1<<32)-1
A=span(v+[allbits])
Q5=(v[0]&v[1])^(v[2]&v[3])
R={x&y for x in A for y in A}
S={x^y for x in R for y in A}
assert len(S)==64*(1+155)
for T in (Q5,allbits^Q5,Q5^v[4]):
    k=32-T.bit_count()
    for x in S:
        inactive=(x&~T).bit_count()
        active=(x&T).bit_count()
        assert active<=3*inactive+(8 if k==12 else 0)
        if k==20 and x!=0: assert inactive>=2
        if x in A:assert active<=3*inactive
print('All five-bit support comparisons passed')
