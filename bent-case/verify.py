"""Reproduce the finite checks in the note. Python 3.10+, standard library only."""
from array import array
from itertools import product


def require(test, message):
    if not test:
        raise AssertionError(message)


def exponent_table():
    # Expand every Frobenius conjugate and index triples by final degree.
    slots = [set() for _ in range(1023)]
    for ell, i, j in product(range(1, 10, 2), range(10), range(10)):
        e = (4**ell + 1) // 5
        v = (2**i + 2**((j + 2*ell) % 10) - e) % 1023
        for _ in range(20):
            slots[v].add((ell, i, j))
            v = (2*v) % 1023
    expected = {183: {(5,5,5)}, 51: {(3,5,9), (5,7,7), (7,9,5)},
                0: {(1,9,7), (9,7,9)}}
    for d, triples in expected.items():
        require(slots[d] == triples, f"bad degree {d}")
        print(f"degree {d:3d} receives {sorted(slots[d])}")
    linear = {2**i for i in range(10)}
    for d in (183, 51):
        orbit = {d * r % 1023 for r in linear}
        require(len(orbit) == 10 and orbit.isdisjoint(linear), "orbit")
    support = {i for i, s in enumerate(slots) if s} | {0} | linear
    deg = max((i + 425) % 1023 for i in support)
    require(deg == 1016, "gap")
    print(f"Support bound {len(support)} residues. Degree after shift {deg}.")
    r = 1023 - deg
    print(f"At least {r} negative signs, at most {2047-2*r} agreements, "
          f"distance at least {2**20 - 2047 + 2*r}.")


def field_check():
    # A full period of nonzero powers proves that the indicated quotient is a
    # field and X is primitive. Encode field elements as binary polynomials.
    q = 1024
    n = q*q - 1
    powers = array('I', [0]) * n
    logs = array('i', [-1]) * (n+1)
    u = 1
    for i in range(n):
        require(u and logs[u] == -1, "short period")
        powers[i], logs[u] = u, i
        u <<= 1
        if u > n:
            u ^= (1 << 20) | (1 << 3) | 1
    require(u == 1, "field period")

    def mul(x, y):
        return powers[(logs[x]+logs[y]) % n] if x and y else 0

    def power(x, k):
        return powers[logs[x]*k % n] if x else 0

    def tr(x):
        z = 0
        for _ in range(20):
            z ^= x
            x = power(x, 2)
        require(z in (0, 1), "absolute trace")
        return z

    # Direct evaluation for lambda = X and all 2^20 inputs, at once for
    # every zero-frequency component using the output histogram.
    hist = {0: 1}
    for i in range(n):
        h = powers[(1+5*i) % n]
        v = h ^ power(h, q)
        hist[v] = hist.get(v, 0)+1
    require(len(hist) == q and hist[0] == 1 and
            all(count == q+1 for a, count in hist.items() if a), "fibers")
    print("Field period 1048575. Fiber at 0 has size 1, all other fibers size 1025.")

    # Exercise the inverse on a binary basis for each nonzero mask.
    # Evaluate the original phase and the formula independently.
    lam = 2
    beta = power(lam, n//5)
    inv = power(1 ^ beta, -1)
    t = next(x for x in powers[::n//15] if x ^ power(x, 4) == 1)
    require(t ^ power(t, q) == 1, "relative trace")
    c = mul(power(lam, -205), inv)
    require(c and power(c, q) == c, "nonzero subfield coefficient")
    successes = 0
    for a in hist:
        if not a:
            continue
        d = mul(a, lam)
        coefs = [(4**ell, mul(inv, power(d, -((4**ell+1)//5))))
                 for ell in (1,3,5,7,9)]
        for i in range(20):
            u = 1 << i
            z = 0
            for k, b in coefs:
                z ^= mul(b, power(u, k))
            require(mul(d, power(z, 4)) ^ power(mul(d, z), 4**9) == u,
                    "polar inverse")
            require(tr(mul(d, power(z, 5))) == tr(mul(t, mul(u, z))), "phase")
            successes += 1
    print(f"Polar inverse and phase checks on basis vectors: {successes}.")


def explicit_family(m):
    # Compare lists of possible monomial origins, preserving the distinction
    # between the fixed terms and the terms from arbitrary linear maps.
    modulus = 2**m - 1
    p = {1 << j for j in range(m)}
    neg = {-x for x in p}

    def add(a, b):
        return {(x+y) % modulus for x in a for y in b}

    fixed = []
    possible = []
    rest = p | add(p, p) | add(add(p, p), neg)
    for e in (-19, -35):
        f = {e*x % modulus for x in p}
        extra = p | add(p, neg) | add(f, p)
        require(len(f) == m and f.isdisjoint(extra), f"fixed term at m={m}")
        fixed.append(f)
        possible.append(extra | f)
        rest |= add(add(f, p), p)
    target = (-1139) % modulus
    require(target not in rest, f"remainder at m={m}")
    matches = {a for a in possible[0] if (target-a) % modulus in possible[1]}
    require(matches == {(-19) % modulus}, f"pair at m={m}")
    require((-35*32) % modulus in fixed[1], "second origin")


if __name__ == "__main__":
    exponent_table()
    field_check()
    for m in range(12, 51):
        explicit_family(m)
    print("Two-variable support checks passed for every m from 12 through 50.")
