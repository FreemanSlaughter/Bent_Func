"""Enumerate all s=2 residual rows and check bounds in common384.md and active384.md."""
from check_cubicfactor import check,light
from check_cosets import cross

def run():
    count=0
    split=0
    kmax=kother=emax=imax=amax=0
    for w,meet,s,a,d,e,z in check():
        if s!=2:
            continue
        twice=2*(480-1-7*w//16-z)-3*(a+d+e)//2
        if 56*twice<1536-3*(d+e)-4*z+cross(a,d,e)+cross(a,e,d):
            continue
        assert not meet and w==384
        count+=1
        if d==e==64:
            split+=1
            continue
        K=17368-35*w//2-30*a-27*(d+e)-36*z
        kmax=max(kmax,K)
        if light(a,d) or light(a,e):
            assert K<30*32
        else:
            kother=max(kother,K)
            assert K<30*16
        if light(a,d) and light(a,e):
            K-=d+e
        imax=max(imax,K)
        assert K<9*64
        for b in (d,e):
            if b>=128 and not light(a,b):
                emax=max(emax,K)
                assert b<160 and K<36*12
        amax=max(amax,a)
        assert a<192
    assert (count,split)==(30,7)
    print("Common radical dimension two, rows:",count,"with two minimum corrections:",split)
    print("Maxima for K, K without light pairs, reduced K, eligible K, a:",
          kmax,kother,imax,emax,amax)
    print("Common radical dimension two eliminated")
    cases=[]
    for w,meet,s,a,d,e,z in check():
        if w!=384 or s!=1 or a>64: continue
        twice=2*(480-1-7*w//16-z)-3*(a+d+e)//2
        required=1536-3*(d+e)-4*z+cross(a,d,e)+cross(a,e,d)
        if 56*twice<required: continue
        assert light(a,d) and light(a,e)
        slack=56*twice-required
        assert z==0 and slack==(2384 if a==0 else 1040)
        assert (8*36-slack//56)**2>64*6*64*(1 if a==0 else 2)
        cases.append((a,d,e))
    assert cases==[(0,184,184),(64,160,160)]
    print("Small even sections excluded",cases)

if __name__=='__main__':
    run()
