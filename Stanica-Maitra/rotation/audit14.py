"""Cross-check the diagonal search on translated systems with planted solutions.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from diagonal14 import *
from invariant14 import B
from radical14 import truth

def read_poly(path):
    with open(path) as p:
        n=int(next(p))
        Z={k:a|(b<<32) for k,a,b in (map(int,line.split()) for line in p)}
    assert len(Z)==n
    return Z

def direct(Z,a):
    # Restrict to a fixed outer assignment by evaluating each outer monomial.
    H={}
    for k,v in Z.items():
        if k&~a&((1<<25)-1):continue
        b=k>>25
        H[b]=H.get(b,0)^v
    # 22 linear equations including the choice of right-hand side.
    columns=[H.get(1<<j,0)&0xffffffff for j in [*range(30),35]]
    rows=[sum(((col>>i)&1)<<j for j,col in enumerate(columns))
          |((H.get(0,0)>>i&1)<<31) for i in range(32)]
    G=Subspace([int(f'{x:032b}'[::-1],2) for x in rows])
    if 0 in G.rows:return 0,[]
    K=[int(f'{x:032b}'[::-1],2) for x in G.kernel(32)]
    x=next(x for x in K if x>>31)
    space=[(x^y)&((1<<31)-1) for y in span(k for k in K if k!=x)]
    # Evaluate the quadratic at every point without Gray code.
    hits=[]
    for z in space:
        y=(z&((1<<30)-1))|((z>>30)<<35)
        r=xor(v for k,v in H.items() if not k&~y)
        if not r and not any(H.get(1<<j,0) for j in range(30,35)):
            hits.extend(a|((y|(b<<30))<<25) for b in range(32))
        else:
            for b in range(32):
                if r==xor(H.get(1<<(30+j),0) for j in bits(b)):
                    hits.append(a|((y|(b<<30))<<25))
    return len(space),hits

def verify(Z,tmp,seed):
    # Check multiple 1024-point outer blocks. Plant a solution by translating
    # the constant term by the value at a known point.
    rng=Random(seed)
    plant=(rng.getrandbits(36)<<25)|rng.randrange(4096)
    Z[0]=Z.get(0,0)^xor(v for k,v in Z.items() if k&~plant==0)
    with open(tmp/'test','w') as f:
        print(len(Z),file=f)
        for k,v in Z.items():print(k,v&0xffffffff,v>>32,file=f)
    with open(tmp/'test') as f:
        r=run([tmp/'diagonal14','4'],stdin=f,check=True,capture_output=True,text=True)
    hits=list(map(int,r.stdout.splitlines()[:-1]))
    assert plant in hits
    for a in [plant%2**25,0,127,1024,2047,4094,*[rng.randrange(4096) for _ in range(5)]]:
        _,points=direct(Z,a)
        assert sorted(points)==sorted(k for k in hits if k%(1<<25)==a)
    print('Recovered planted solution and matched 11 outer checks',seed)

def coordinate_check():
    # Independent evaluation of every basis vector, including both origins.
    lifts,gen=basis()
    pos=[(layers(x)&127)*128+((layers(x)>>7)^(layers(x)&127)) for x in range(16384)]
    assert sorted(pos)==list(range(16384))
    for v in [*gen,lifts[7+(31<<8)],lifts[1+(1<<3)+(5<<8)]]:
        t=table(v)
        x=truth(v)
        assert all(((b&v).bit_count()&1)==((x>>i)&1)==((t>>pos[i])&1) for i,b in enumerate(B))
    print('Matched all basis tables in both coordinate systems')

if __name__=='__main__':
    coordinate_check()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        compile_tools(tmp)
        for seed,case in enumerate([(7,0,31),(1,1,5)]):
            prepare(*case,tmp/'poly')
            verify(read_poly(tmp/'poly'),tmp,seed)
