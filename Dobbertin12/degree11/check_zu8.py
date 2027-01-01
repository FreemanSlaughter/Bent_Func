"""Final scalar calculation. Supply the first screen and the Gram executable."""
from fractions import Fraction as F
from math import isqrt
import sys, subprocess
from collections import defaultdict
def root(n):
    return F(isqrt(10**12*n)+1,10**6)
def pair(h,g,a):
    # Two Walsh supports, with their signed overlap fixed by P.
    s=F(128-a,128)*2**(h+g)
    o=max(abs(s),2**max(0,2*(h+g-4)) if max(h,g)==4 or s else 0)
    return F(2**h+2**g,2)-(o-s)/2**(max(h,g)+1)
def zero(a):
    r=4*(isqrt(a)//4)
    return 128*F(a+r*(r+4),2*r+4)+2*a
def solve(m,h,g,a,j,tag,d,y,v):
    i,k=divmod(m,10)
    s=256-a
    if (m,h,g)==(22,24,24):
        assert tag in (4,5,6)
        j=max(j,76 if tag==5 else 79)
    if (m,h,g)==(23,24,24):d=max(4,d)
    j=max(j,{(13,14,24):71,(23,14,14):71,(13,24,24):68,
             (23,14,24):69,(24,14,24):65}.get((m,h,g),0))
    bs=min(root(s),pair(h//10,g%10,a))+min(root(s),pair(g//10,h%10,a))
    base=56*j+14*a+max(0,18*a-zero(a))
    best=100000
    for same in (False,True):
        om=0 if same else ({1:128,2:128,3:160,4:176}[k]-a)//2
        V=max([0,0,0,16,30][i],v if same else 0)
        Y=y if same else 0
        W=({1:0,2:0,3:4,4:10}[k] if same else 0)
        for e in range(max(d,12 if a==64 else 0),s+1,2):
            flags=max(Y+W,d,V-e,om+Y-e,(V+om+Y-e+1)//2)
            cost=base+28*e+max(0,18*s-256*root(s),18*s-128*bs-36*e)+24*flags
            best=min(best,cost)
    return best-6256

rows=[]
for row in open(sys.argv[1]):
    if row.startswith('R0 '):rows.append(tuple(map(int,row.split()[1:])))
    else:print(row.strip())
assert len(rows)==71
data=''.join('%d %d %d\n'%key for key in sorted(set(r[:3] for r in rows)))
raw=subprocess.run([sys.argv[2]],input=data,text=True,capture_output=True,check=True).stdout
G=defaultdict(list)
for row in raw.splitlines():
    m,h,g,d,y,v,count=map(int,row.split())
    G[m%100,h,g].append((m//100,d,y,v))
assert len(G[22,24,24])==3
tested=0
gap=100000
for m,h,g,a,j in rows:
    cases=G[m,h,g] if m in (13,14,22,31,41) or (m in (23,24) and h==14) else [(0,0,0,0)]
    for T in cases:
        tested+=1
        x=solve(m,h,g,a,j,*T)
        if x<=0:print('Unresolved',m,h,g,a,j,T,float(x))
        gap=min(gap,x)
print('Refined comparisons',tested,'minimum excess in units of 1/56',gap)
assert tested==73 and gap==F(48,5)
