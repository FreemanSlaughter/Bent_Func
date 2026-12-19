"""Direct distances of the saved sign tables to all affine words."""
from pathlib import Path
from collections import Counter

def check(name, bits, peak):
    assert len(bits)==2048 and set(bits)=={0,1}
    counts=Counter()
    for a in range(2048):
        d=sum(b^((a&x).bit_count()&1) for x,b in enumerate(bits))
        counts[d]+=1
        counts[2048-d]+=1
    assert min(counts)==1024-peak//2
    print(name,'nonlinearity',min(counts),'nearest affine words',counts[min(counts)])

def perm(x,s,m):
    return sum(((x>>j)&1)<<((s+m*j)%11) for j in range(11))

def rotation(mults,tables):
    bits=[None]*2048
    i=0
    for x in range(2048):
        if bits[x] is not None or x.bit_count()&1:
            continue
        for m in mults:
            for s in range(11):
                a=perm(x,s,m)
                bits[a]=0 if x==0 else tables[0][i-1]
                bits[a^2047]=0 if x==0 else tables[1][i-1]
        i+=1
    assert i==len(tables[0])+1==len(tables[1])+1
    return bits

def orbit21(x,mode):
    cycle=[1,2,4,3,6,7,5]
    for r in (1,2,4):
        for t in range(7):
            y=0
            for j in range(3):
                v=(x>>(3*j))&7
                if v:
                    shift=-t if j==2 and mode&1 else t
                    y|=cycle[(r*cycle.index(v)+shift)%7]<<(3*j)
            c=x>>9
            if c and mode&2:
                c=1+(c-1+(1,2,4).index(r))%3
            yield y|(c<<9)

def group(mode,table):
    bits=[None]*2048
    i=0
    for x in range(2048):
        if bits[x] is None:
            for y in orbit21(x,mode):
                assert bits[y] in (None,table[i])
                bits[y]=table[i]
            i+=1
    assert i==len(table)
    return bits

def digits(s):
    return [int(b) for b in s]

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions.")
    root=Path(__file__).resolve().parent
    tables=[[(m>>i)&1 for i in range(21)] for m in (0x646f8,0x3a98e)]
    check('Order 55',rotation((1,3,9,5,4),tables),64)
    first,s,t=(root/'best.txt').read_text().splitlines()
    peak,c,d=map(int,first.split())
    assert peak==68 and [93-2*sum(digits(a)) for a in (s,t)]==[c,d]
    check('Rotation',rotation((1,),[digits(s),digits(t)]),peak)
    for mode in range(4):
        first,s=(root/f'best{mode}.txt').read_text().splitlines()
        assert list(map(int,first.split()))==[64,mode]
        check(f'Mode {mode}',group(mode,digits(s)),64)
