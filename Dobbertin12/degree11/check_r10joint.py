"""Verify the joint cell inequality for t=1056. See r10joint.md."""
from check_r10pairs import forms, hr, Q, mul, sq, gram, states

def local(i,phase,q,x,y,f,g,m,u):
    v=f^u
    s=q^m
    h=-7*(x+y)**2-8*(x-y)**2
    if phase==1:
        h+=8160-1792*m-(2048*f+1536*u+1536*v)*(1-m)
        h+=32*(1-2*q)*(x+y)-(x+y)**2
    else:
        h+=8192+2432*q-256*m-1552*s-4096*(q==x==0)
        if i==5:
            h-=3072*u*(1-m)+64*v*(1-s)+512*f*(1-q)*(1-m)+3584*v*q*m
        else:
            h-=3136*v*(1-s)+1024*f*(1-q)*(1-m)+3072*u*q*(1-m)+512*v*q*m
    return h

def bound(p,i,j):
    # The rows are f,u,f+u. Columns use levels of m,q+m,or both q and m.
    F,U=sq(Q),sq(p)
    V=F^U
    def floor(H,G):
        return gram(tuple(sorted(mul(H,G))))
    S=set(Q)^set(p)
    T=mul(Q,p)
    A=(8192+8160)*1024+2432*528-15*1024**2-4096
    A-=256*(512-(512>>i))+1552*(512-(512>>j))
    if i==5:
        A-=3072*floor(U,p)+64*floor(V,S)+512*floor(F,T)+3584*floor(V,T)
    else:
        A-=3136*floor(V,S)+1024*floor(F,T)+3072*floor(U,T)+512*floor(V,T)
    # A now covers all of the Z costs. Keep wt L and the gated f.
    A-=1536*(floor(U,p)+floor(V,p))
    allowance=A-2048*floor(F,p)-1792*(512-(512>>i))
    return allowance, A-2048*floor(F,p), A-768*(512-(512>>i))

if __name__=='__main__':
    results={4:[],5:[]}
    for i in (4,5):
        for s in states(0):
            assert local(i,*s)>=0
    for p in forms():
        i,j=hr(p),hr(set(p)^set(Q))
        if (i,j) in ((5,4),(4,5)):
            results[i].append(bound(p,i,j))
    for i in (5,4):
        a=results[i]
        assert len(a)==27
        remaining,L,w=map(max,zip(*a))
        print(i,9-i,len(a),remaining,L,w)
        if i==5:
            assert remaining<0
        else:
            assert L<1792*512 and w<1024*629
