"""Check the pointwise inequalities in bias8constant.md at all mask endpoints."""
from itertools import product

def even_x():
    # Last label, v with the stated common sign adjustment.
    for d in (0, 1):
        observed = {}
        for a, b in product(range(-18, 19), repeat=2):
            if (a-2+4*d)%8 or (b-2+4*d)%8 or (a+b-4)%16:
                continue
            v=a+b
            cost=(648-a*a-b*b)//4-48*d
            observed[v]=min(observed.get(v,999), cost)
            for g in ((-1,0) if d else (0,1)):
                assert cost+g*v >= (8-28*g if d else 36*g)
        assert observed==({-28:8, -12:24, 4:40, 20:56} if d else
                          {-28:64, -12:112, 4:32, 20:80, 36:0})
    for a,b in product(range(-16,17,4),repeat=2):
        if (a+b-4)%16:
            continue
        cost=(512-a*a-b*b)//4-28-64*int(a*b==0)
        for g in (-2,0,2):
            assert cost+g*(a+b)>=min(4*g,-28*g)

def odd_x():
    # The sign of A has been absorbed on a pair with T=M=1 and K=0.
    for a,b in product(range(-18,19),repeat=2):
        if (a-2)%8 or (b+2)%8 or (a-b-4)%16:
            continue
        pi=(a-2)//8%2
        assert pi==(b+2)//8%2
        cost=(648-a*a-b*b)//4
        assert cost>=112*pi and cost>=96*pi+36-(a-b)

def even_z():
    # Work with signed values rZ. Allow every correction when V is nonzero.
    for k,Q in product(range(9),range(2)):
        L=k//2%2
        b=int(k<=2 or k>=7)
        S=2 if k in (1,8) else L-2*b
        B=b^(L*Q)
        J=(B,B^L)
        template=tuple((1-2*(L^Q))*(1-2*Q-2*sign*S) for sign in (1,-1))
        assert all((g-1-4*j)%8==0 for g,j in zip(template,J))
        for a,c in product(range(-15,18,4),repeat=2):
            if (a-1-4*J[0])%8 or (c-1-4*J[1])%8:
                continue
            parity=[(z-g)//8%2 for z,g in zip((a,c),template)]
            O=sum(v*(1-j) for v,j in zip(parity,J))
            cost=(512-(a-1)**2-(c-1)**2)//4-28*sum(J)-48*O
            for nonzero in (0,1):
                if not nonzero and any(parity):
                    continue
                lo,hi=((-26,30) if nonzero else (-2,30)) if L else (
                    ((-22,26) if nonzero else (2,2)) if b else (-30,34))
                for lam in (-2,0,2):
                    assert cost+lam*(a+c)>=min(lo*lam,hi*lam)
if __name__=='__main__':
    even_x()
    odd_x()
    even_z()
    print("All pointwise comparisons for the two channels verified.")
