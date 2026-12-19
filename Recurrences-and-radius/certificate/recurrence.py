"""Direct finite checks, independent of the hand proofs."""
from itertools import product

def cyclic(k,n):
    values = []
    for x in range(2**n):
        bits = [x>>i & 1 for i in range(n)]*2
        values.append(sum(all(bits[i:i+k]) for i in range(n))%2)
    return min(sum(bit ^ ((c&x).bit_count()%2) ^ d for x,bit in enumerate(values))
               for c in range(2**n) for d in (0,1))

def field(n,i):
    # F4=F2[t]/(t^2+t+1), with the coefficient of t in the high bit.
    M = ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
    s = 0
    for x in product(range(4),repeat=n):
        a = M[x[0]][x[1]] ^ M[x[-2]][x[-1]]
        if i==2:
            a ^= x[-1]
        for u,v,w in zip(x,x[1:],x[2:]):
            a ^= M[M[u][v]][w]
        s += 1-2*(a ^ M[a][a])
    return s

def check():
    for k in (2,3,4):
        u = [cyclic(k,n) for n in range(k, 2*k+1)]
        predicted = 2*sum(u[:-2])
        print('Cyclic, degree',k,'for lengths k through 2k:',u,'prediction at 2k:',predicted)
        assert u[-1]!=predicted
    assert [cyclic(3,n) for n in (3,4,6)] == [1,4,18]
    for i,n in [(2,6),(1,7)]:
        a,b,c = [field(j,i) for j in (n-3,n-2,n)]
        print('Field of order 4, i =',i,'at length',n,'actual',c,'predicted',4*b+12*a)
        assert (a,b,c) == ((-4,16,144) if i==2 else (32,112,960))
if __name__=='__main__':
    check()
