"""Final high pair in balanced rank ten. See r10b54.md."""
from check_r10joint import forms, hr, Q, mul, sq, gram, states

def check():
    for phase,q,x,y,f,g,m,u in states(1):
        v=f^u^(m*q)
        r=(x+y)**2
        s=(x-y)**2
        A=-169*r-156*s
        B=-13*(r+s)
        if not phase:
            H=(1-2*m)*(x+y)
            zero=int(q==x==0)
            D=f^(m*q)
            A+=13852*13-6400*13*zero-768*39*u-640*13*D
            B+=1885*8-104*64*zero-13*32*D-13*192*(u+v)
            assert A>=H*(32*u-12)*39
            assert B>=0
        else:
            occ=32*(1-2*q)*(x-y)-s
            A+=60520*3+18*occ-39536*m-2240*3*v
            A-=(47744*f+36928*u+24448*(f^u))*(1-m)
            B+=629*24+occ-71*16*m-7*192*v
            B-=(53*64*u+14*64*(f^u))*(1-m)
            assert A>=0
            assert B>=2112*(f+g)
    count=0
    for p in forms():
        if (hr(p),hr(set(p)^set(Q)))!=(5,4):
            continue
        count+=1
        F=sq(Q)
        U=sq(p)
        def floor(H):
            return gram(tuple(sorted(H)))
        a,b,c,d=map(floor,[mul(F,p),mul(U,p),mul(F^U,p),F^mul(Q,p)])
        A=13852*13*1024+60520*3*1024-325*1024**2-6400*13
        A-=768*39*232+640*13*d+39536*496+47744*a+36928*b+24448*c+2240*3*184
        assert A < -39*155648
        B=1885*8*1024+629*24*1024-26*1024**2-104*64
        B-=13*32*d+13*192*(184+260)+71*16*496+53*64*b+14*64*c+7*192*184
        assert B<2112*640
        assert B-71*16*32<2112*(528+2*a)
        assert a>=50
        assert B<2112*(496+2*a)+13*192*36
    assert count==27
    print('Balanced (5,4) bounds passed over all 27 records.')
if __name__=='__main__':
    check()
