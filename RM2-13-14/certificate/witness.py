"""Write the two example words and check explicit quadratic witnesses."""
from pathlib import Path
def mul(x,y):
    z=0
    while y:
        if y&1: z ^= x
        x <<= 1
        if x&16: x ^= 19
        y >>= 1
    return z

def tr16(x):
    y = mul(x,x)
    t = x ^ y
    return t ^ mul(mul(t,t),mul(t,t))

def f(i):
    x,y,z,u,v=i%16,i//16%16,i//256%16,i//4096%2,i//8192%2
    a=mul(x,x)
    n=mul(x,mul(a,a))
    w=mul(u ^ (7*v),n)
    return tr16(mul(x,mul(y,z))) ^ w ^ mul(w,w)

for n,want in [(13,3696),(14,7488)]:
    word=[f(i) for i in range(1<<n)]
    assert set(word)=={0,1}
    Path(f'f{n}.txt').write_text(''.join(map(str,word)) + '\n')
    masks=[0,1,3,2][:1<<(n-12)]
    errors=[sum(word[4096*j+i] ^ ((i&m).bit_count()&1) for i in range(4096)) for j,m in enumerate(masks)]
    signs=[int(s>2048) for s in errors]
    errors=[min(s,4096-s) for s in errors]
    assert sum(errors)==want
    print(n, 'slope masks',masks,'constant bits',signs,'distances',errors,'total',sum(errors))
    a=word[:]
    for j in range(n):
        for i in range(1<<n):
            if (i>>j)&1: a[i]^=a[i^(1<<j)]
    assert max(i.bit_count() for i,b in enumerate(a) if b)==3
