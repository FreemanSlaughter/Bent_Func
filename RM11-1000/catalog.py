from geometry import *
from pathlib import Path
def orbits(full):
 B = {}
 orbs = []
 for row in TABLE:
  p=tuple(map(int,row[0]))
  for y in (p,rot(p),rot(rot(p))):
   if y in B:continue
   orb=[y];B[y]=len(orbs)
   for u in orb:
    for v in ([frob(u),rot(u)] if full else [frob(u)]):
     if v not in B:orb.append(v);B[v]=len(orbs)
   orbs.append(orb)
 return orbs,B
A,I=orbits(True);C,J=orbits(False)
assert len(A)==13 and len(C)==29
print(*(len(a) for a in A));print(*(len(c) for c in C))
print(*(J[rot(c[0])] for c in C))
print(*(I[c[0]] for c in C))
for a in A:print(*(sum(incident(a[0],x) for x in b) for b in A))
for c in C:print(*(sum(incident(c[0],x) for x in d) for d in C))
