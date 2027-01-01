def solve(L):
 d={}
 for a,b in L:
  while a and (k:=a.bit_length()) in d:
   x,y=d[k];a^=x;b^=y
  if not a:
   if b:return None,0
   continue
  d[a.bit_length()]=a,b
 x=0
 for j in sorted(d):
  v,z=d[j]
  if (v&x).bit_count()%2!=z:x|=1<<(j-1)
 return x,len(d)
def q(x):return (x&(x>>1)&85).bit_count()%2
def C(x):return (x&(x>>1)&85).bit_count()//2%2
M=[m for m in range(256) if m.bit_count()<=3]
for l in open('points'):
 h,e,*s=map(int,l.split())
 z,r=solve((sum(1<<i for i,m in enumerate(M)if x&m==m),C(x)^int(x in s)) for x in range(256) if q(x)==e)
 if not r:continue
 assert r==84,r
 V=[i for j,i in enumerate(M)if z>>j&1]
 print(h,e,len(V),*V)
