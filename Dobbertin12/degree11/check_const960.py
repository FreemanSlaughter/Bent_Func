"""Rank eight at 960. Scalar costs scaled by 28."""
from math import isqrt
from itertools import product,combinations_with_replacement
D=10**6
def cost(n):
    return max(0,18*n*D-128*(1+isqrt(n*D*D)))
def profiles(n):
    S=set()
    for i,j in product(range(5),repeat=2):
        if i+j<4: continue
        for c,d in product((-1,0,1),repeat=2):
            if i+j==4 and c*d and c*d*(128-n)<0: continue
            w=128+c*(128>>i)
            u=(w+128-n+d*(128>>j))//2
            v=w-u
            if 0<=u<=256-n and 0<=v<=n and w:S.add((i,j,u,v))
    return sorted(S)

def triple(R,n):
    for h,(v,m) in enumerate(zip(zip(*R),(999,999,256-n,n))):
        if h==1:continue
        if 2*max(v)>sum(v) or sum(v)>2*m:return None
    for i,(s,k,_,_) in enumerate(R):
        v=s,R[i-1][1],R[i-2][1]
        if 2*max(v)>sum(v):return None
    z=sum(t[3] for t in R)//2
    return D*(max(280,7*sum(t[2] for t in R))+14*(n-z))+sum(cost(z-t[3]) for t in R)

def floor(i,k):
    return (46,56,58 if k==2 else 54,60,70 if k==0 else 66)[i]

S=profiles(120)
lim=2992*D
assert 106*28<2992<107*28
def main():
    pos=set()
    one=set()
    for i,k,u,v in S+[(0,4,0,0)]:
        f=7*(136+u)+5*(120-v)
        if 28*floor(i,k)+f<=2992:pos.add((i,k,u,v))
        if 28*64+f<=2992:assert (i,k,u,v)==(4,0,0,120)
        h=max(280,14*u)+14*(120-v)
        if D*(28*floor(i,k)+h)+cost(v)<=lim:one.add((i,k,u,v))
        assert D*(28*72+h)+cost(v)>lim
    assert pos=={(0,4,0,0),(0,4,64,64),(4,0,0,120)}
    assert one=={(3,1,28,84)}
    print('F paired residuals',sorted(pos),'F single component',one)
    flags=set()
    for g in [1,2]:
        for i,k in product(range(1,5),range(5)):
            if i+k<4:continue
            for r in range(0,17,16):
                # r is a bias on a codimension-g flat. For g=2 we only need its upper bound.
                if g==2:r=16
                for b in (0,1):
                    u=min(256>>g,256>>k)>>b
                    if 28*floor(i,k)+28*68-7*(u+r)<=2992:
                        flags.add((g,i,k,r,u))
    print('One polar and affine components',sorted(flags))
    # k=0 permits either bias 0 or 128 on a hyperplane.
    assert flags=={(2,2,2,16,64),(1,2,2,16,64),(1,3,1,16,128),(1,3,1,0,128),
                   (1,4,0,16,128),(1,4,0,0,128),(1,4,1,16,128),(1,4,1,0,128)}
    extra={
     ((1,3,28,36),(3,1,28,84),(4,0,0,120)):81,
     ((1,3,60,68),(3,1,28,84),(4,1,32,88)):77,
     ((1,4,32,32),(4,0,0,120),(4,1,32,88)):78,
     ((2,3,44,52),(3,2,44,68),(4,0,0,120)):79,
     ((2,3,60,68),(3,1,28,84),(4,1,32,88)):77}
    seen=set()
    short=set()
    pair=set()
    for R in combinations_with_replacement(S,3):
        if sum(t[2] for t in R)>139:continue
        f=triple(R,120)
        if f is None or f+72*28*D>lim:continue
        if f+76*28*D>lim:
            if tuple(t[:2] for t in R)==((2,2),(3,1),(3,1)):pair.add(R)
            assert tuple(t[:2] for t in R)!=((2,2),(4,2),(4,2))
            continue
        if R in extra:
            assert f+extra[R]*28*D>lim
            seen.add(R)
            continue
        else:short.add(R)
        assert f+84*28*D>lim
    assert seen==set(extra)
    for row in sorted(short):print('J at least 76',row)
    assert all(tuple(t[:2] for t in row) in {((2,2),(3,1),(3,1)),((2,2),(2,2),(4,0))} for row in short)
    match=pair|{R for R in short if R[2][1]==1}
    assert all(R[0]==(2,2,36,60) and R[1]==(3,1,28,84) and R[2] in {(3,1,36,92),(3,1,28,84)} for R in match)
    # Three independent components without T.
    cur={(0,0)}
    for _ in range(7):
        cur={(a+u,b+v) for a,b in cur for _,_,u,v in S if u and a+u<=214 and b+v<=480}
    assert {(a,b) for a,b in cur if 28*80+7*a/2+14*(120-b/4)<=2992}=={(208,480)}
    assert all(v>=84 or (u,v)==(36,60) or i==1 for i,_,u,v in S if 28<=u<=40)
    # Three independent components with T.
    for R in combinations_with_replacement([t for t in S if 0<t[2]<=53],3):
        if triple(R,120) is None:continue
        z=sum(t[3] for t in R)//2
        f=sum(t[2] for t in R)*7*D+sum(cost(z-t[3]) for t in R)+cost(120-z)
        assert f+86*28*D>lim
    print('Three-component tests passed.')

import itertools
V=[1<<i for i in range(8)]
def ext(a,b):return sumfilter([x|y for x in a for y in b if not x&y])
def sumfilter(S):
 z=set()
 for s in S:z^={s}
 return z
pairs=[sum(s) for s in itertools.combinations(V,2)]
q=[3,12,48,192]
C=set(sum(s) for s in itertools.combinations(q,2))
def ker(Q):
 U={}
 for a in pairs:
  p=sum(1<<i for i in ext(Q,[a]));s={a}
  while p:
   i=p.bit_length()
   if i not in U:
    U[i]=(p,s);break
   p^=U[i][0];s^=U[i][1]
  else:yield s
def sp(B):
 A=[set()]
 for x in B:A +=[y^x for y in A]
 return A
def rk(a):
 s={0}
 for i in V:
  p=sum(x^i for x in a if x&i)
  s |= {p^x for x in s}
 return len(s).bit_length()-1
def tp(a):return (rk(a)//2,rk(a^set(q))//2)
for d in [85,23,15]:
 P=C^{d}
 B=list(ker(P))
 s=set()
 for a,b in itertools.combinations(sp(B),2):
  if ext(a,b)==P:
   s.add(tuple(sorted([tp(a),tp(b),tp(a^b)])))
 print(d,s)
 assert not s or d==15 and s=={((2,2),(3,1),(3,1)),((2,2),(4,2),(4,2))}
assert not list(ker(C))
assert not list(ker(C^ext(q,{5})))
main()
