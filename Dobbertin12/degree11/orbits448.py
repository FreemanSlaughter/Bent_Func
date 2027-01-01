from itertools import permutations
C=[e for e in range(16) if e.bit_count() in (0,3,4)]
maps=[]
for p in permutations(C):
 w=[0]*16
 for j in range(16):
  y=p[0];x=0
  for i in range(4):
   if j>>i&1:x^=C[i+1];y^=p[0]^p[i+1]
  w[x]=y
 assert [w[i] for i in C]==list(p)
 maps.append(w)

# All scalar slopes of the form affine plus a multiple of L, of weight <= 8.
def mask(u):
    return sum(1<<i for i in u)

Z=mask(C)
seen=set()
for a in range(32):
    r=mask(i for i in range(16) if (a&(16+i)).bit_count()%2)
    for w in (r,r^Z):
        if w.bit_count()>8 or w in seen: continue
        S=[i for i in range(16) if w>>i&1]
        images=[mask(m[i] for i in S) for m in maps]
        seen.update(images)
        stab=[m for m,i in zip(maps,images) if i==w]
        covered=set()
        orbs=[]
        for c in range(1<<16):
            if c.bit_count()%2==0 or c in covered: continue
            orbs.append(c)
            support=[k for k in range(16) if c>>k&1]
            covered.update(mask(m[i] for i in support) for m in stab)
        assert len(covered)==32768
        print('{'+','.join(map(str,[w,*orbs]))+'},')
assert len(seen)==47
