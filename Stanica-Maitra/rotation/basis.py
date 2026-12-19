"""Choose a basis of the invariant quartics in antipodal coordinates."""

def bitset(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


def transform(x, a, b):
    return sum(1 << ((a*i+b) % 14) for i in bitset(x))


def columns(a):
    group = [(k, b) for k in {pow(a, r, 14) for r in range(6)} for b in range(14)]

    def orb(i):
        return sorted({transform(i, k, b) for k, b in group})

    def newvar(o):
        # Replace the lower seven coordinates by t and the upper by t+z.
        # Each set bit indexes a monomial (t-support << 7) | z-support.
        p = 0
        for i in o:
            u, v = i >> 7, i & 127
            c = u
            while True:
                p ^= 1 << (((u ^ c) | v) << 7 | c)
                if not c:
                    break
                c = (c-1) & u
        return p

    # m records the combination of the original orbit sums.
    base = {}
    reps = [i for i in range(16384) if i.bit_count() == 4 and i == orb(i)[0]]
    for i in sorted(reps, key=lambda i: len(orb(i))):
        p, m = newvar(orb(i)), 1 << i
        while p:
            k = max(bitset(p), key=lambda y: ((y>>7).bit_count(), (y&127).bit_count(), y))
            if k not in base:
                base[k] = (p,m)
                break
            p ^= base[k][0]
            m ^= base[k][1]
    assert len(base) == len(reps)
    out = sorted([((k>>7).bit_count(), (k&127).bit_count(), m, p)
                  for k,(p,m) in base.items()], reverse=True)
    return out, orb
