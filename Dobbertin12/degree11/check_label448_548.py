"""Slope floor and simultaneous integer tests at w=548, M=L and u=512.
Uses NumPy 2 and SciPy. The numerical LP supplies masks only."""
import numpy as np
from itertools import product
from scipy.optimize import linprog
from check_bal10 import wh
from check_label548 import E as affine, L as inner, q as quadratics


def slopes():
    outer=1-inner
    r=(36-abs(((1-2*quadratics)*outer)@(1-2*affine[:64]).T))//2
    i,j=np.where(r==6)
    mu=quadratics[i]^affine[j]
    mu^=(mu@outer!=6)[:,None]
    assert len(mu)==672 and np.all(mu@outer==6)
    best=10000
    for alpha in affine[(affine@inner)==16]:
        for t in mu:
            hit=t*outer
            h=alpha@hit
            missed=affine^(t*inner)
            base=48*6+42*(6-hit[63])
            first=7*(26+h)+6-h+np.min(28*(missed@((1-hit)*alpha))+4*(missed@(hit*alpha)))
            second=7*(32-h)+h+14*np.min(missed@(1-hit))
            best=min(best,base+first,base+second)
    assert best>732
    print('Slope floor',best)


x=np.arange(1024)
e=x%64
y=x//64
ec=np.bitwise_count(e).astype(int)
yc=np.bitwise_count(y).astype(int)
L=inner[e]
delta=np.isin(ec,[1,4,6]).astype(int)
S=L-2*delta
Q=(yc+1)//2%2
A=(y==0).astype(int)
B=A^L*Q^delta
d=2*((yc+1)//2)-3
Rsign=1-2*(Q^L)
G=Rsign*(d-2*S)
G1=Rsign*(d+2*S)
ztable=[]
for j,u,r,g in sorted(set(zip(B,L,G,G1))):
 ct=((j==B)&(u==L)&(r==G)&(g==G1)).sum()
 zz=[]
 for c in range(-15+4*j,18,8):
  for d1 in range(-15+4*(j^u),18,8):
   if (c-r+d1-g)%16!=0:continue
   zz.append((c+d1,c-d1,(c+d1)**2,(c-d1)**2))
 ztable.append((ct,zz))
def solve(a,typ):
 al=np.bitwise_count(a&(64+e)).astype(int)%2
 r=Q^al;m=L;q=r^m
 g=[0,0,((y//2%2)*(y%2))][typ]
 l=[0,(y%2)^1,(y%2)^(y//2%2)^1][typ]
 k=A^g^l*(1-al)
 D=delta^L*al
 f=k^D^L^L*r
 classes=q+2*L+4*k+8*delta*(1-L)
 classes+=16*al
 classes+=32*Q+64*A+128*np.bitwise_count(y&3).astype(int)
 _,ids,indx,ct=np.unique(classes,return_index=True,return_inverse=True,return_counts=True)
 E=np.array([wh((indx==j).astype(int)) for j in range(len(ids))]).T
 O=np.array([wh((indx==j).astype(int)*(1-2*f)*L) for j in range(len(ids))]).T
 M,counts=np.unique(np.c_[E,O],axis=0,return_counts=True)
 E,O=np.split(M,2,axis=1)
 # variables z0,z1,balance,c,d, E,O,fx,fz,he,ho
 t=len(ztable);h=len(ids);j=len(M)
 z0,z1,bo,c,d=range(5)
 EE,OO,Fx,Fz,He,Ho,N=np.cumsum([5,h,h,h,t,j,j])
 obj=np.zeros(N);obj[:3]=1024**2,1024**2,1
 obj[Fx:Fz]=ct;obj[Fz:He]=[cc for cc,_ in ztable]
 obj[He:]=-np.tile(counts,2)
 masks=[]
 for w in (1,-1):
  for i in range(j):
   v=np.zeros(N);v[EE:OO]=w*E[i];v[He+i]=-1;masks.append(v)
   v=np.zeros(N);v[OO:Fx]=w*O[i];v[Ho+i]=-1;masks.append(v)
   v=np.zeros(N);v[c]=w*32;v[He+i]=-1;masks.append(v)
   v=np.zeros(N);v[d]=w*32;v[Ho+i]=-1;masks.append(v)
 for i,x in enumerate(ids):
  for a0,a1 in product(range(-18,19,2),repeat=2):
   if (a0-2*q[x]-4*f[x])%8!=0 or (a1-a0-4*L[x]-8*D[x])%16!=0:continue
   u=a0+a1;v=a0-a1
   z=np.zeros(N);z[:3]=u*u,v*v,int(not a0 or not a1)
   z[EE+i]=-u;z[OO+i]=-v*(1-2*f[x])*L[x];z[Fx+i]=1
   masks.append(z)
 for i,(cc,zz) in enumerate(ztable):
  for u,v,uu,vv in zz:
   z=np.zeros(N);z[[z0,z1,c,d,Fz+i]]=uu,vv,-u,-v,1;masks.append(z)
 bounds=[(None,None)]*N
 bounds[bo]=(0,None)
 bounds[z0]=(None,1)
 bounds[z1]=(None,1)
 z=linprog(-obj,A_ub=np.array(masks),b_ub=np.zeros(len(masks)),bounds=bounds)
 assert z.success and z.fun<0
 p,b,zeta,h0,h1,*w=map(int,np.rint(z.x[:Fx]*1000000))
 assert zeta>=0
 Eword=np.array(w[:h])[indx]
 Oword=np.array(w[h:])[indx]*L*(1-2*f)
 upper=sum(int(max(abs(u),32*abs(h0))+max(abs(v),32*abs(h1)))
           for u,v in zip(wh(Eword),wh(Oword)))
 lower=(p+b)*1024**2+zeta
 # Recheck directly on every point without compressing the label classes.
 for i in range(1024):
  costs=[]
  for u in range(-18,19,2):
   if (u-2*q[i]-4*f[i])%8:continue
   for v in range(-18,19,2):
    if (v-u-4*L[i]-8*D[i])%16:continue
    costs.append(int(Eword[i])*(u+v)+int(Oword[i])*(u-v)
                 -p*(u+v)**2-b*(u-v)**2-zeta*(not u or not v))
  lower+=min(costs)
  costs=[]
  for u in range(-15+4*B[i],18,8):
   for v in range(-15+4*(B[i]^L[i]),18,8):
    if (u-G[i]+v-G1[i])%16:continue
    costs.append(h0*(u+v)+h1*(u-v)-p*(u+v)**2-b*(u-v)**2)
  lower+=min(costs)
 assert lower>upper
 return lower-upper


if __name__=='__main__':
 slopes()
 margins=[solve((1<<k)-1+off,typ)
          for k,off,typ in product(range(1,7),(0,64),range(3))]
 print('Integer tests',len(margins),'minimum margin',min(margins))
