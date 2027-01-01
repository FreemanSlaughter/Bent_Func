"""Exact upper bounds in the balanced case at the boundary weight 532. See boundary532.md."""
from check_bal10 import arrays, product, verify, definitions
from pathlib import Path
import json
import numpy as np
def model(t,trial,raw=False):
    st=[]
    B0,r,d,E=definitions(464)
    x=np.arange(1024);names=[]
    for e in range(4):
        M=(e==3)^(t and e&1)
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
                V=(a-G)//8%2
                st.append(dict(Z=1,e=e,ll=(l//16)%2,D=B,G=G,V=V,dtest=G*c,P=P,DP=B^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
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
                add(-y[d]*x,-46);add(y[d]*x,210)
            if n:eq(y['D']*x,94 if e==3 else 46)

    for i in range(4):
        a,b=(i&1),(i>>1)
        ch=(-1)**(((y['e']&1)*a+(y['e']>>1)*b)%2)
        for j in [-1,1]:
            add(j*ch*y['v'],1024)
            add(j*ch*(1-2*(y['e']==3))*y['v'],2048)

    B0,r,d,E=definitions(464);x=np.arange(1024)
    for e,B,G in names:
        eq(y['Z']*(y['e']==e)*(y['D']==B)*(y['G']==G),np.count_nonzero((x%4==e)&(B0==B)&(r*d==G)))
    for sg in [-1,1]:add(sg*y['dtest'],6144)
    P=y['P']*(1-y['Z'])
    H=y['P']*y['Z']*(y['e']!=3)


    if trial==0:obj=P
    if trial==1:
        add(-P,-128)
        obj=H
    if trial==2:obj=H
    if trial>=3:
        add(H,0)
        if trial<=5:add(-P,-128)
        else:add(P,0)
        section=y['e']!=3
        total=y['vv']+y['ll']*section
        if trial==9:add(-total,-64)
        obj=[y['pi'],y['V'],y['V']*section,y['pi'],y['vv'],total,y['pi']][trial-3]
    if raw:return st,y,rows,obj,y["Z"],[1024,1024]
    return rows,obj,y['Z'],[1024,1024]

if __name__=='__main__':
    certs=json.loads(Path(__file__).with_name('bal532.json').read_text())
    for t in (0,1):
        for j,limit in enumerate([152,24,125,24,88,29,46,79,95,21]):
            c=certs[10*t+j]
            num=verify(model(t,j),c)
            assert num<limit*c[0]
            print('532 normal form',t,'inequality',j,'upper floor',num//c[0])
