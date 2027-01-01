from itertools import product
from math import isqrt
def ceilroot(n,f=128):return isqrt(n*f*f-1)+1 if n else 0
def tw(i,k):
 return {(0,4):46,(1,3):32,(1,4):46,(2,2):30,(2,3):36,(2,4):38,(3,3):40,(3,4):42,(4,4):44}[tuple(sorted((i,k)))]
def tri(x,y,z):return 2*max(x,y,z)<=x+y+z
def trace(i,k):return i%2 if i+k==4 else 0 if min(i,k)==1 else -1
pairs=[(i,k) for i in range(1,5) for k in range(5-i-1,5)]
def ok(x,y,z):
 i,k=x;j,t=y;l,w=z
 if not (tri(i,j,l) and tri(i,t,w)and tri(k,t,l)and tri(k,j,w)):return False
 v=[trace(*u)for u in (x,y,z)]
 return min(v)<0 or not sum(v)%2
def jprice(x,y,z):
 i,k=x;j,t=y;l,w=z
 m=72 if tuple(sorted((x,y,z))) in [((2,2),(3,1),(3,1)),((2,2),(4,2),(4,2))] else 76
 if min(k,t,w)==0:m=64+tw(*next(p for p in [x,y,z] if p[1]))/2
 if min(i,j,l)==1:m=max(m,80)
 return m
import sys
records={}
heavy={}
for row in open(sys.argv[1]):
 p,y,z,d,b,c,t=map(int,row.split())
 records[p,y,z]=(d,b,c)
 key=tuple(sorted([p,y,z]))
 if key in heavy:assert heavy[key]==t
 heavy[key]=t
def lower(x,y,z,nonzero,det,high=False):
 i,k=x;j,t=y;l,w=z
 j0=jprice(x,y,z)
 a=128-(128>>k);s=256-a
 e=0 if k>1 else (18 if min(j,t,l,w)>2 else 12) if k else max(tw(j,t),tw(l,w))
 b=min(ceilroot(s),64*((1<<j)+(1<<w)))+min(ceilroot(s),64*((1<<t)+(1<<l)))
 v=[0,0,0,16,30][i]
 f=4 if x==(3,1) else 0
 d=B=C=0
 if det:
  if not high:
   p=tuple(10*h+r for h,r in (x,y,z))
   if p not in records:return 99999
   d,B,C=records[p]
  else:j0=max(88,j0)
 omega=0
 if nonzero:
  omega=[64,32,16,0,0][k]
  B=C=0
 fixed=max(56*j0,56*64+28*d,56*64+2*B)
 cost=14*a+max(0,16*a-ceilroot(a))
 ans=99999
 for r in range(e,96):
  charge=max(f,v-r,omega+f-r,(v+omega+f-r+1)//2)
  add=28*r+max(0,18*s-ceilroot(s,256),18*s-b-36*r)
  ans=min(ans,cost+add+max(fixed+24*charge,56*64+2*C-24*r))
 return ans
assert len(records)==150
count=0
left=[]
for x,y,z in product(pairs,repeat=3):
 if y>z or not ok(x,y,z):continue
 count+=1
 if lower(x,y,z,False,False)>6256:continue
 assert x in [(2,2),(3,1),(4,1),(4,0)]
 for flag in (True,False):
  for high in (True,False):
   v=lower(x,y,z,flag,True,high)
   if v<=6256:left.append((x,y,z,flag,high,v))
print("1024 rank triples",count,"before the last block argument",left)
assert left==[((2,2),(4,2),(4,2),True,False,6077)]
for d,t in [(24,16),(16,24)]:
 assert all(56*64+28*d+14*96+16*96-ceilroot(96)+28*r+
            max(0,18*160-2560-36*r,18*160-ceilroot(160,256))+
            24*max(t-r,0)>6256 for r in range(96))
print("1088 surviving two-label profiles in scalar mask order")
left=[];initial=0;afterZ=0
for row in open(sys.argv[2]):
 if row.startswith("H3 "):print(row.strip());continue
 a=row.split()
 cost,p,d=map(int,a[:3])
 labs=[tuple(map(int,x.split('.'))) for x in a[3:6]]
 profile=tuple(sorted(x[0] for x in labs))
 if profile in ((13,31,40),(22,22,40)):continue # old exclusions
 assert a[6]=="40.0.136" and d==0
 initial+=1
 cost+=12000*p+min(88000*28,64000*28+1000*heavy[profile])
 if cost>3264000:continue
 afterZ+=1
 # I on K=0 has at least four points for rank six
 if 3 in [x[0]%10 for x in labs]:cost+=48000
 if cost<=3264000:
  left.append(labs)
  print(*a[3:6],"remaining units of 1/28000",3264000-cost)
print(initial,afterZ,len(left))
assert (initial,afterZ,len(left))==(25,16,10)
# Tie the leaf data to the ordering in the previous paper, then check the
# numerical conclusions of the three-label and minimum-support arguments.
from pathlib import Path
here=Path(__file__).resolve().parent
priorlog=(here/'extension_checks.txt').read_text().split("Checking pairj1088.cpp")[-1]
old=[r.split()[3:] for r in priorlog.splitlines() if r.startswith("3 ") and len(r.split())==10]
assert len(old)==8
from collections import defaultdict
h3=defaultdict(list)
for r in open(sys.argv[2]):
 if r.startswith("H3 "):
  _,ix,p,d,w=r.split()
  h3[int(ix)].append((int(p),int(d),w))
assert set(h3)=={2,3,5,7,8}
for r in (here/'gram8_inputs.txt').read_text().splitlines():
 ix,cap,*labels=r.split()
 ix,cap=int(ix),int(cap)
 assert labels==old[ix-1]
 values=[(0,0,0)]+[tuple(map(int,z.split('.'))) for z in labels]
 a=sum(x[1] for x in values)//4
 h=sum(x[2] for x in values)//4
 sizes=[sum(x[2] for i,x in enumerate(values) if (i&b).bit_count()%2)//2-h for b in range(1,8)]
 assert h==136 and min(sizes)>=0
 if ix<=5:
  minimum=min([cap+1]+[t[0] for t in h3[ix]])
  assert (a,minimum,max(sizes))=={2:(48,12,48),3:(52,8,52),5:(50,10,50)}[ix]
  assert 28*87+14*a+(14 if ix!=3 else 12)*minimum+sum(max(0,18*v-ceilroot(v)) for v in sizes)>3264
 else:
  assert a==72 and cap*12==3264-28*72-14*a
  assert all(d==64 or w=="40.0.136" for p,d,w in h3[ix])
  assert 64*6>cap*12 and 28*72+14*a+6*(64-16)>3264
print("Three-label costs checked against all five saved profiles.")
kept=[]
for row in open(sys.argv[2]):
 if row.startswith('H3 '):continue
 a=row.split()
 labs=[tuple(map(int,x.split('.'))) for x in a[3:6]]
 profile=tuple(sorted(x[0] for x in labs))
 if labs not in left:continue
 if profile!=(22,31,31):
  kept.append(' '.join(a[3:6]))
  continue
 assert [x[0] for x in labs]==[31,31,22]
 assert all(136-n+u==64 for i,u,n in labs[:2])
 size=sum(x[2] for x in labs)//2-labs[2][2]
 gap=3264000-int(a[0])-12000*int(a[1])-28000*72
 assert (size,gap) in ((74,44000),(78,21600))
 assert (size+96)*128000//20-128000*8>gap
assert len(kept)==len(set(kept))==8
print("After the hand arguments, eight constant-matrix profiles remain at 1088.")
for profile in kept:print(profile)
