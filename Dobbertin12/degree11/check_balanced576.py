"""Exact upper bounds in the balanced case at rank two and weight 576. See balanced576.md."""
from check_bal10 import arrays, product, verify, definitions
from pathlib import Path
import json
import numpy as np
from check_bal10 import wh
def model():

    st=[]
    B0,r,d,E=definitions(464)
    x=np.arange(1024); x=(x&1)|((1^np.bitwise_count(x&126).astype(int))&1)<<1;names=[]
    for e in range(4):
        M=int(e==3)
        for A in [0,1]:
            for a,i in product(range(-18,19,4),range(-16,17,4)):
                if (a-2+4*(A^M))%8 or (i-4*A)%8:continue
                u,v=a-i,a+i
                P=((v-2+4*M)//8)%2
                st.append(dict(e=e,vv=((v-2+4*M)//16)%2,pi=((a-2+4*(A^M))//8)%2,D=A,P=P,DP=A^P,u=u,v=v,s=u*u,b=v*v,origin=int(i==0)))
        L=int(e==3)
        for B,G in sorted(set(zip(B0[x%4==e],(r*d)[x%4==e]))):
            names.append((e,B,G))
            for a,b in product(range(-15+4*B,18,8),range(-15+4*(L^B),18,8)):
                c,l=a+b,a-b
                P=((l-4*L)//8)%2
                st.append(dict(Z=1,e=e,ll=(l//16)%2,D=B,G=G,dtest=G*c,P=P,DP=B^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
    y=arrays(st)
    rows=[]
    def add(a,b):rows.append((a,int(b)))
    def eq(a,b):add(a,b);add(-a,-b)
    eq(y['s'],1024**2);eq(y['b'],1024**2)
    for s in (-1,1):
        add(s*y['v'],1024)
        add(y['c']+s*y['u'],32768)
        add(s*32*y['u']+y['os'],1024**2)
    add(32*y['c']-y['os'],0);add(-y['origin'],-1)
    for e in range(4):
        for n in [0,1]:
            x=(y['e']==e)&(y['Z']==n)
            eq(x.astype(int),256)
            for d in ['D','DP']:
                add(-y[d]*x,-32);add(y[d]*x,224)


    for i in range(4):
        a,b=(i&1),(i>>1)
        ch=(-1)**(((y['e']&1)*a+(y['e']>>1)*b)%2)
        for j in [-1,1]:
            add(j*ch*y['v'],1024)
            add(j*ch*(1-2*(y['e']==3))*y['v'],2048)

    B0,r,d,E=definitions(464);x=np.arange(1024); x=(x&1)|((1^np.bitwise_count(x&126).astype(int))&1)<<1
    for e,B,G in names:
        eq(y['Z']*(y['e']==e)*(y['D']==B)*(y['G']==G),np.count_nonzero((x%4==e)&(B0==B)&(r*d==G)))
    for sg in [-1,1]:add(sg*y['dtest'],6144)



    X=1-y['Z']
    for d in ['D','DP']:
        add(-X*y[d],-232);add(X*y[d],792)

    return y,rows,y['Z']
y,r,g=model()
P=y['P']*(1-g)
H=y['P']*g*(y['e']!=3)
N=y['vv']
Np=y['ll']*(y['e']!=3)
pi=y['pi']
a=[(P,0),(N,0),(H,0),(Np,0),(-pi,-12)]
L=(y['e']==3)*1
Hp=y['P']*g
B1=g*(y['D']^Hp)
C1=g*(((1-2*L)*y['c']-2+8*B1)//16%2)
dX=y['D']*(1-g)
G=y['G']
a+=[(-C1,-12)]
a+=[(s*(1-2*Hp)*L*y['l'],1024) for s in [1,-1]]
x=np.arange(1024);flat=x&1&(1^np.bitwise_count(x&126).astype(int))
B,r0,d0,E0=definitions(464)
from collections import Counter
cs=Counter()
for j in range(2048):
 h=flat*((r0<0)^((np.bitwise_count(x&j)&1)==1)^(j>>10))
 key=tuple(int(np.sum(h*((r0*d0)==vv)))for vv in [1,-3,5])
 cs[key]+=1
for coeff in [1,-1]:
 a.append((coeff*L*(1-2*Hp)*y['c'],1024))
 a.append((coeff*y['l']*y['G'],6144))
def oncase(z):
 rr=a.copy()
 for i,f in zip(z,[1,-3,5]):
  t=Hp*(G==f);rr.extend([(t,i),(-t,-i)])
 return rr

def trials():
 def base(rr,o):return r+rr,o,g,[1024,1024]
 yield 'P',base([],P),128
 yield 'N',base([(P,0)],N),64
 yield 'outside H',base([(P,0),(N,0),(-pi,-12)],H),128
 yield 'outside N1',base([(P,0),(N,0),(-pi,-12),(H,0)],Np),64
 assert len(cs)==15
 for z in sorted(cs):
  name=str(z)
  extras=oncase(z)
  if z==(64,64,0):
   yield name+' E',base(extras,pi),25
   yield name+' -D',base(extras,-dX),-232
   yield name+' D',base(extras,dX),696
  elif z in [(78,49,1),(80,48,0)]:
   yield name+' E',base(extras,pi),16
   yield name+' -D',base(extras,-dX),-232
   yield name+' D',base(extras,dX),792
  else:
   yield name+' energy', (r[:1]+r[2:]+extras,y['s'],g,[1024,1024]),1024**2
if __name__=='__main__':
 specs=list(trials())
 certs=json.loads(Path(__file__).with_name('balanced576.json').read_text())
 assert len(specs)==len(certs)
 for (label,data,limit),cert in zip(specs,certs):
  val=verify(data,cert)//cert[0]
  print(label,'<=',val)
  assert val<limit
