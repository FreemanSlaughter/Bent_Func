from math import isqrt
from fractions import Fraction as F
def root(n):return F(isqrt(n*10**10)+1,100000)
def pair(h,g,a):
 s=F(128-a,128)*2**(h+g)
 o=max(abs(s),2**max(0,2*(h+g-4)) if max(h,g)==4 or s else 0)
 return F(2**h+2**g,2)-(o-s)/2**(max(h,g)+1)
def zero(a):
 r=4*(isqrt(a)//4)
 return 128*F(a+r*(r+4),2*r+4)+2*a
def price(i,k):
 return [46,56,58,60 if k==1 else 62,66 if k else 70][i]
def zceil(a):
 # optimise sum with both frequencies of z giving shifted copies
 def val(x): return F(x,2)+max(0,F(x,2)-8)
 return 256*max(val(x)+(val(y)-val(x))*F(a-x*x,y*y-x*x)
        for x in range(0,17,4) for y in range(x+8,265,8) if x*x<=a<=y*y)
def calc(m,h,a):
 i,k=divmod(m,10)
 u,t=divmod(h,10)
 w,b=divmod(h if m==4 else m,10)
 s=256-a;j=max(price(i,k),price(u,t))
 bs=min(root(s),pair(u,b,a))+min(root(s),pair(w,t,a))
 p=56*j+14*a+max(0,18*a-zero(a))
 if not i:p=56*j+14*a+max(0,18*a-zero(a),18*a-zceil(a))
 if p>6256:return
 D=0 if not k else 2+2*(k if (i+k==4 and not i%2) or min(i,k)==1 and i+k>4 else i if i+k==4 else min(i,k))
 e=max(D,46 if not a else 24 if a==64 else 10 if k==i==2 and a==96 else 0)
 best=(10000,)
 for same in (True,False):
  o=0 if same else max(0,([128,128,128,160,176][k]-a)//2)
  v=[0,0,0,16,30][i]
  w=[0,0,0,4,10][k] if same else 0

  for r in range(e,s+1,2):
   flags=max(D,w,v-r,o-r,(v+o-r+1)//2)
   value=p+28*r+max(0,18*s-256*root(s),18*s-128*bs-36*r)+24*flags
   best=min(best,(value,r,flags,same))
 if best[0]<=6256:
  kept.append((m,h,a))
  print("%02d %02d %3d"%(m,h,a),"margin",6256-best[0])
kept=[]
for i in range(5):
 for k in range(4-i,5):
  for a in (128-(128>>k),128,128+(128>>k)):
   if k!=4 or a!=128:calc(10*i+k,4,a)
  if i:
   for a in (120,136):calc(4,10*i+k,a)
assert len(kept)==19
