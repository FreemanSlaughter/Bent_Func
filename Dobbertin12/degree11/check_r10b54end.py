"""End of the balanced (5,4) case. See r10b54end.md."""
from itertools import combinations
from check_r10pairs import forms, hr, Q, mul, sq, gram, states


def floors(p):
    F,U=sq(Q),sq(p)
    return [gram(tuple(sorted(h))) for h in
            (mul(F,p),mul(U,p),mul(F^U,p),F^mul(Q,p))]


def rows(state):
    z,q,x,y,f,g,m,u=state
    v=f^u^(m*q)
    X=1-z
    H=(1-2*m)*(x+y)
    K=(1-2*(m^q))*(y-x)
    if X:
        assert (H-2+8*u)%16==(K-2+8*v)%16==0
    A=X*((H-2+8*u)//16%2)
    B=X*((K-2+8*v)//16%2)
    O=B*(1-v)
    I=B*v
    basic=[(x+y)**2,(x-y)**2,X,z,-X*(x==q==0),-X*u,-X*v,-z*v,-X*(f^(m*q)),
           -z*m,-z*f*(1-m),-z*u*(1-m),-z*(f^u)*(1-m),z*(32*(1-2*q)*(x-y)-(x-y)**2)]
    yield basic+[-A], X*H*(1-4*u)
    basic.extend([-X*u,-A])
    yield basic,-O
    yield basic,I
    yield basic,-I
    yield basic+[-O],I
    yield basic+[-O],-I


def bounds(p):
    a,b,c,d=floors(p)
    basic=[1024**2,1024**2,1024,1024,-1,-260,-184,-184,-d,-496,-a,-b,-c,0]
    yield basic+[-28],12192
    basic.extend([-268,-12])
    yield basic,-22
    yield basic,4
    yield basic,-180
    yield basic+[-20],48
    yield basic+[-20],-136


cert=[
    (468,[-221,-208,240396,241944,79872,33696,0,12096,19968,52528,64640,50496,28032,22,29952]),
    (3328,[-13,-13,15080,15096,3328,0,2496,1344,416,3248,4224,3392,896,1,2496,0]),
    (448,[-8,-7,9276,8160,4288,0,1376,0,448,1792,2048,1536,1536,1,2240,128]),
    (2304,[-8,-7,9276,8160,4224,0,0,0,1824,1792,2048,1536,1536,1,864,192]),
    (7488,[-130,-117,150748,136272,46592,0,23712,2688,5824,29792,35072,26752,21760,15,34944,0,24128]),
    (3328,[-13,-13,15080,15096,3328,0,832,1344,2080,3248,4224,3392,896,1,832,0,3328])
]


def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))


def check():
    for state in states(1):
        for (c,w),(a,y) in zip(cert,rows(state),strict=True):
            assert c>0 and min(w[4:])>=0 and c*y+dot(w,a)>=0
    n=0
    for p in forms():
        if (hr(p),hr(set(p)^set(Q)))!=(5,4):
            continue
        n+=1
        for (c,w),(b,y) in zip(cert,bounds(p),strict=True):
            assert -dot(w,b)>c*y
    assert n==27
    print('Six integer inequalities passed for all 27 normal forms.')


def shortened():
    # The support of the symmetric minimum occupies the low 46 bits.
    S=[x for x in range(256) if x.bit_count() not in (3,4,5,6)]
    T=[x for x in range(256) if x not in S]
    assert S[0]==0 and len(S)==46
    mask=(1<<46)-1
    mon=[x for x in range(256) if x.bit_count()<=4]
    rows={}
    for m in mon:
        v=sum(1<<i for i,x in enumerate(S+T) if x&m==m)
        while v:
            k=v.bit_length()-1
            if k not in rows:
                rows[k]=v
                break
            v^=rows[k]
    assert len(rows)==len(mon)==163
    assert [v for k,v in rows.items() if k<46]==[mask]
    cols=[]
    for i in range(46,256):
        v=1<<i
        for k in range(i,45,-1):
            if v>>k&1 and k in rows:
                v^=rows[k]
        cols.append((v>>46,v&mask))
    # No nonempty word of projected weight at most four.
    d={0:0}
    for (x,a),(y,b) in combinations(cols,2):
        assert x^y not in d
        d[x^y]=a^b
    assert all(x not in d for x,_ in cols)
    # Join triples with pairs to get all projected weight-five words.
    counts=set()
    for (x,a),(y,b),(z,c) in combinations(cols,3):
        s=x^y^z
        if s in d:
            k=(a^b^c^d[s]^1).bit_count()
            counts.update([k,46-k])
    assert counts=={10,36}
    print('Shortened quartic dimension 1. Inside counts for five outside errors',sorted(counts))


if __name__=='__main__':
    check()
    shortened()
