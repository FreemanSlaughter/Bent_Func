"""Rank six with J independent of all internal coordinates."""
from fractions import Fraction as R
from math import isqrt


def root(x):
    return R(isqrt(x * 10**12)+1, 10**6)


def spaces(n,r,basis=()):
    if not r:
        yield basis
        return
    a = basis[-1].bit_length() if basis else 0
    for x in range(1<<a, 1<<n):
        if not any((x >> (u.bit_length()-1)) & 1 for u in basis):
            yield from spaces(n, r-1, basis+(x,))


def q(x):
    return (x & (x >> 1) & 21).bit_count() % 2


def patterns(b,r):
    n = 6+b
    A = [x for x in range(1<<n)
         if q(x) ^ ((x>>6) if b else (x&1)^((x>>1)&1))]
    masks = [sum(1<<x for x in A if (x&u).bit_count()%2)
             for u in range(1<<n)]
    out = set()
    total = 0
    for B in spaces(n,r):
        total += 1
        cells = [sum(1<<x for x in A)]
        for form in B:
            cells = [piece for v in cells for piece in (v&masks[form], v&~masks[form])]
        out.add(tuple(sorted(v.bit_count() for v in cells)))
    expected = R(1)
    for i in range(r):
        expected *= R((1<<n)-(1<<i), (1<<r)-(1<<i))
    assert total == expected
    return sorted(out)


def penalties(k,r,b,n,a,j):
    if k == 0 and r >= 2:
        d = (1-R(1,1<<r))*(1-R(2,1<<r))
        return [(R(n,16<<b), R(64-j,16)),
                (R(14 if b else 16,8),R(32-j,8)), (0,R(64-j,8)),
                (R(2,3)*d*(4 if b else 6),0), (0,R(2,3)*d*max(0,19-j))]
    if k == 1 and r >= 1:
        cases = [(R(n,16<<b), R(64-j,16)), (R(n-max(a),8<<b),0),
                 (0,R(32-j,8)), (0,R(64-j,8))]
        if r >= 2:
            cases[2] = (R(14 if b else 16,8),R(32-j,8))
            cases.append((0,R(48-j,8)))
        return cases
    if k == 2:
        if r:
            assert not b
            return [(0,R(64-j,16)), (R(n,16),R(32-j,8)), (R(n+16,16),0)]
        return [(0,R(64-j,16)), (R(n,16<<b),0)]
    return [(0,0)]


def check(b):
    N = 64<<b
    n = 64 if b else 36
    unshifted = R(68*n,N)+7-R(1,8)
    offset = 7-R(4*n,N)-R(1,8)
    rest = set()
    count = 0
    gaps = []
    for r in range(6-b):
        for a in patterns(b,r):
            for k in range((5-b-r)//2+1):
                # t is the active count of the fiber with zero residual label.
                for t in sorted(set(a)) + ([-1] if 2*k+r < 5-b else []):
                    m = (N>>r)-t if t >= 0 else 0
                    h = max(R(1),R(32,N)*((N-n)-R(m,1<<k)))
                    uv = (1<<(k+1))*sum(root(v) for v in a)
                    if t >= 0:
                        uv -= R(2,1<<(k+b))*root(t)-R(t,8<<(2*k+2*b))
                    shifted = uv+offset
                    for j in range(8,26):
                        count += 1
                        for p,w in penalties(k,r,b,n,a,j):
                            g = max(R(7,4)*(j+h)+R(7,2)*p+3*w-unshifted,
                                    R(7,4)*(j+h)+3*p+3*w-shifted)
                            if g <= 0:
                                rest.add((b,k,r,t,j))
                            else:
                                gaps.append(g)
    print('Balanced' if b else 'Weight 1152', 'tested', count, 'rows')
    print('Remaining (b,k,r,t,j)', sorted(rest))
    print('Smallest strictly positive margin', min(gaps))
    return rest


if __name__ == '__main__':
    assert check(1) == {(1,1,0,64,j) for j in range(8,12)} | {(1,1,1,28,8)}
    assert check(0) == {(0,2,0,36,j) for j in range(8,11)}
    for m in range(8,13):
        z = 64-2*m
        l = (z+root(63*(4096-z*z)))/64
        assert R(7,4)*(16+R(m,4))+R(1,8) > R(67,2)-2*(8-l)
    assert R(7,4)*(8+R(23,2))+3*R(28,16)+(8*28-32*root(28))/32 > 41-R(1,8)
    gap = R(7,4)*(8+R(43,4))+3*R(36,16)+R(162-72,16)-(R(181,4)-R(1,8))
    assert gap == R(1,16)
    print('Final comparisons passed. Last gap',gap)
