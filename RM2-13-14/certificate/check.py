"""Independent field arithmetic, polar-rank check and explicit distance witnesses."""
from itertools import combinations

def multiply(x,y):
    a = 0
    for i in range(4):
        if (x>>i)&1:
            a ^= y<<i
    for i in (6,5,4):
        if (a>>i)&1:
            a ^= 19<<(i-4)
    return a

def power(x,n):
    y=1
    for i in range(n):
        y=multiply(y,x)
    return y

def trace(x):
    r=x^power(x,2)^power(x,4)^power(x,8)
    assert r in (0,1)
    return r

def trace4(x):
    r=x^multiply(x,x)
    assert r in (0,1)
    return r

def vars12(v):
    return v&15,(v>>4)&15,(v>>8)&15

def polar_basis(v):
    xs=vars12(v)
    bits=[]
    def push(y):
        bits.extend(trace(multiply(1<<j,y)) for j in range(4))
    for i in range(3):
        push(multiply(xs[i],xs[(i+1)%3]))
    for x in xs:
        for y in xs:
            push(multiply(power(x,2),y))
    for i in range(3):
        push(multiply(xs[i],power(xs[(i+1)%3],4)))
    for x in xs:
        for y in (1,7):
            bits.append(trace4(multiply(y,power(x,5))))
    assert len(bits)==66
    return sum(b<<i for i,b in enumerate(bits))

basis={}
for a,b in combinations([1<<i for i in range(12)],2):
    row=polar_basis(a^b)^polar_basis(a)^polar_basis(b)
    while row and row.bit_length() in basis:
        row ^= basis[row.bit_length()]
    if row:
        basis[row.bit_length()]=row
assert len(basis)==66
print('polar rank',len(basis))

def evaluate(v):
    x,y,z=vars12(v)
    return trace(multiply(x,multiply(y,z)))^((v>>12)&trace4(power(x,5)))

for n in (12,13):
    table=''.join(str(evaluate(v)) for v in range(1<<n))
    with open(f'f{n}.txt','w') as f:
        f.write(table+'\n')
    score,w=min((sum(int(bit) ^ (int(v>=4096) & ((w&v).bit_count()%2)) for v,bit in enumerate(table)),w) for w in range(16))
    assert score == {12:1800,13:3696}[n]
    print('n',n,'witness u*parity(x &',w,') distance',score)
