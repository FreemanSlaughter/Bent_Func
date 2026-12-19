"""Enumerate cyclically invariant homogeneous functions through eight bits."""
from collections import Counter

def orbit_terms(n,d):
    seen = set()
    for i in range(1<<n):
        if i.bit_count()!=d or i in seen:
            continue
        orbit = {(i<<j | i>>(n-j)) & ((1<<n)-1) for j in range(n)}
        seen.update(orbit)
        yield sum((sum((x&m)==m for m in orbit) % 2)<<x for x in range(1<<n))

def bent_count(n):
    q=1<<n
    total=Counter()
    for d in range(2,n+1):
        terms = list(orbit_terms(n,d))
        table = 0
        for k in range(1,1<<len(terms)):
            table ^= terms[(k&-k).bit_length()-1]
            if abs(q-2*table.bit_count())!=1<<(n//2):
                continue
            if all((table ^ permutation(table,a,n)).bit_count() == q//2 for a in range(1,q)):
                total[d]+=1
    return total

def permutation(table,a,n):
    return sum(((table>>(x^a))&1)<<x for x in range(1<<n))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions are required.")
    for n in (2,4,6,8):
        z = bent_count(n)
        assert set(z)=={2}
        print(n, "bits, bent functions by degree",sorted(z.items()))
