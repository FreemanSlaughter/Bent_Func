"""Integer cost checks in the balanced (4,5) case. See r10b45.md."""
from check_r10pairs import states

# Digits are rational multipliers cleared by the indicated common denominators.
# Cost fields are U, l, a, b, c, H(16U-6), -H(1-U), -H.
def cost(params,weights):
    p,n,nx,nz,vx,vz,d,o,e=params
    assert min(params)>=0
    for phase,q,x,y,f,g,m,u in states(1):
        v=f^u^(m*q)
        score=-p*(x+y)**2-n*(x-y)**2
        if not phase:
            H=(1-2*m)*(x+y)
            score+=nx-vx*v+d*H-e*(x==q==0)
            terms=(u,0,0,0,0,H*(16*u-6),-H*(1-u),-H)
        else:
            score+=nz-vz*v+o*(32*(1-2*q)*(x-y)-(x-y)**2)
            terms=(0,m,f*(1-m),u*(1-m),(f^u)*(1-m),0,0,0)
        assert score>=sum(i*j for i,j in zip(terms,weights))
    return 1024*(nx+nz+16*d)-232*(vx+vz)-(p+n)*1024**2-e

def check():
    # Bounds with a common denominator of 351.
    k=[544*351,211792,249728,21184*9,17024*9,351,0,0]
    A=cost([71*13,64*13,2732*351,323000*3,0,2240*9,1170,106,1280*351],k)
    assert A<sum(i*j for i,j in zip(k,[184,480,56,40,56,-51200]))
    # Denominator 130480.
    k=[112320,130480,166016,131904,49536,0,0,0]
    A=cost([533,520,150579*4,75531*8,5616*16,396*112,117*4,46,16848*16],k)
    B=A-sum(i*j for i,j in zip(k,[216,480,56,40,56]))
    assert B<32*k[1] and B<21*k[2]
    # The three cases for the Z costs.
    for j,(a,b,c,ac) in enumerate([(56,64,56,112),(60,56,60,120),(60,40,56,140)]):
        def zmin(k):
            return 480*k[1]+a*k[2]+b*k[3]+c*k[4]+(ac-a-c)*min(k[2],k[4])
        if j<2:
            # Denominators 112320 and 468.
            k=[112320,1631*80,2594*64,229*576,86*576,0,0,0]
            A=cost([41*13,520,429*1404,25177*24,89856,77*576,468,46,12*22464],k)
            assert A-zmin(k)<224*k[0]
            k=[134*468,18004*4,22496*4,1968*36,928*36,0,468,0]
            A=cost([23*13,286,707*468,27710*12,80*468,560*36,0,28,320*468],k)
            assert 216*k[0]+zmin(k)-A>=14976*468
        else:
            # Denominators 2128, 21 and 14.
            k=[2128,16*112,128*16,96*16,96*16,0,0,0]
            A=cost([8,7,550*16,510*16,58*16,0,14,1,262*16],k)
            assert A-zmin(k)<228*k[0]
            k=[94*21,256*7,2048,512*3,512*3,0,21,0]
            A=cost([8,7,2854*3,2720*3,160*3,0,0,1,1360*3],k)
            assert 216*k[0]+zmin(k)-A>=14976*21
            assert 224*k[0]+zmin(k)-A>=15728*21
            k=[152*14,128*14,2048,768*2,768*2,0,0,14]
            A=cost([8,7,4400*2,4080*2,464*2,0,0,1,2096*2],k)
            assert 224*k[0]+zmin(k)-A>=16080*14
    print('All balanced (4,5) cost bounds passed.')
if __name__=='__main__':
    from check_r10last import forms, hr, Q, basis, cov, isotropic, plane
    from check_r10pairs import gram, mul, sq
    tested=0
    for p in forms():
        if (hr(p),hr(set(p)^set(Q)))!=(4,5):
            continue
        tested+=1
        f,u=sq(Q),sq(p)
        for g,k in [(f,56),(u,40),(f^u,56)]:
            assert gram(tuple(sorted(mul(g,p))))>=k
        r,s=basis(p)
        if not (cov(Q,r)&s).bit_count()%2:
            a,b,h=isotropic(p,r,s)
            assert h in (3,4) and plane(a,b)
    assert tested==27
    check()
