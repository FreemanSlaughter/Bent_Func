"""Shared states and spectral constraints for j8balanced.md."""
from check_bal10 import wh, arrays,product,verify
import numpy as np
from functools import cache
from check_bal548 import anf,sq
x=np.arange(1024)
e=x%256;y=x//256
k=np.bitwise_count(e).astype(int)
L=k>>1&1
b=1^((k&3)==3)^(k>>2&1)
Q=(y==3)*1
B=b^L*Q
R=1-2*(L^Q)
d=1-2*Q
S=L-2*b
S[(k==1)|(k==8)]=2
T1=-R*S
G=R*d+2*T1;G1=R*d-2*T1
assert (B.sum(),(B^L).sum())==(232,328)
assert not np.any((G-1-4*B)%8+(G1-1-4*(B^L))%8)
assert abs(wh(d)).sum()==2048 and abs(wh(S)).sum()==2560
assert set(abs(wh(d)))=={0,512} and set(abs(wh(S)))=={0,256}
@cache
def model():
 st=[]
 for M in [0,1]:
  for D in [0,1]:
   for a,i in product(range(-18,19,4),range(-16,17,4)):
    if (a-2+4*(D^M))%8 or (i-4*D)%8:continue
    u,v=a-i,a+i
    P=((v-2+4*M)//8)%2
    st.append(dict(M=M,vv=((v-2+4*M)//16)%2,pi=((a-2+4*(D^M))//8)%2,D=D,P=P,DP=D^P,u=u,v=v,s=u*u,b=v*v,origin=int(i==0),a=a,i=i))
  for D,J,K in sorted(set(zip(B[L==M],G[L==M],T1[L==M]))):
   for a,b in product(range(-15+4*D,18,8),range(-15+4*(M^D),18,8)):
    c,l=a+b,a-b
    P=((l-4*M)//8)%2
    V=(a-J)//8%2
    V1=(b-J+4*K)//8%2
    st.append(dict(Z=1,M=M,ll=(l//16)%2,D=D,G=J,K=K,V=V,V1=V1,cost=V*(1-D)+V1*(1-(D^M)),diff=V^V1,P=P,DP=D^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
 t=arrays(st);Z=t['Z'];X=1-Z;M=t['M'];rows=[]
 def add(a,b):rows.append((a,int(b)))
 def eq(a,b):add(a,b);add(-a,-b)
 def ab(a,b):add(a,b);add(-a,b)
 eq(t['s'],1024**2);eq(t['b'],1024**2)
 for s in (-1,1):
  add(s*t['v'],1024)
  add(t['c']+s*t['u'],32768)
  add(s*32*t['u']+t['os'],1024**2)
 add(32*t['c']-t['os'],0);add(-t['origin'],-1)
 for j in range(2):
  for n in [0,1]:
   h=((M==j)&(Z==n)).astype(int)
   m1=120 if j else 136
   eq(h,4*m1)
 ab((1-2*M)*t['v'],16384)
 for k in ['u','c','l']:
  ab((1-2*M)*t[k],2048)
 for j,B0,G0,K0 in sorted(set(zip(L,B,G,T1))):
  eq(Z*(M==j)*(t['D']==B0)*(t['G']==G0)*(t['K']==K0),np.count_nonzero((L==j)&(B==B0)&(G==G0)&(T1==K0)))
 for key in ('l','c'):
  ab(t['K']*t[key],2560);ab((t['G']-2*t['K'])*t[key],2048)
 t['DX']=t['D']*X;t['DPX']=t['DP']*X;t['PX']=t['P']*X;t['PZ']=t['P']*Z
 t['H']=t['PZ']*(1-M);t['H1']=t['PZ']*M
 t['Vout']=t['V']*(1-M)
 t['PXout']=t['PX']*(1-M)
 t['N']=t['vv']*(1-t['P'])*X
 t['Np']=t['ll']*(1-M)*Z*(1-t['P'])

 add(-t['PX'],-184)
 return rows,t

from pathlib import Path
rows,t=model()
Z=t['Z'];M=t['M'];tv=t['V']+t['V1']
P=t['PX'];D=t['DX'];V=t['V'];W=t['diff'];pi=t['pi'];c=t['c'];u=t['u'];v=t['v'];l=t['l']
for a in (P,D):
 rows.extend([(-a,-184),(-a*(1-M),-40),(-a*M,-40)])
TYPES=sorted(set(zip(L,B,G,T1)))
truth=np.array([(L==l)*(B==b)*(G==g)*(T1==k) for l,b,g,k in TYPES],int)
state=np.array([(t['M']==l)*(t['D']==b)*(t['G']==g)*(t['K']==k)*Z for l,b,g,k in TYPES],int)
U=t['DPX'];s=1-2*M;ca=(1-2*D)*s;h=s*(1-2*P)
e0=[(j*(16*P-6)*s*v,51200) for j in [1,-1]]
def cut(ch,mask,tr=truth,st=state):
 g=t[ch]
 co=np.array(mask[:-1])@st
 k=mask[-1]
 f=wh((np.array(mask[:-1])@tr)*R)
 return (1024*co*g-k*g*g,1024*sum(np.maximum(0,abs(f)-k)))
