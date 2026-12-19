"""Quartic and autocorrelation tests for six sixteen-point configurations.

Call check(index, E) with the model index and the list of 16 points. Coordinates
are bits 0,...,9 of an integer, paired consecutively from the low end.
Only the Python standard library is used.
"""
from functools import reduce
from itertools import combinations
from operator import xor


# Monomials are represented by masks of their variable sets.
FULL = (1 << 10) - 1
BITS = tuple(1 << i for i in range(10))
J = {3 << i for i in range(0, 10, 2)}
J2 = {a | b for a, b in combinations(J, 2)}
PAIRS = tuple(map(sum, combinations(BITS, 2)))
TRIPLES = tuple(map(sum, combinations(BITS, 3)))
QUARTICS = tuple(map(sum, combinations(BITS, 4)))
SLOT = {a: i for i, a in enumerate(PAIRS)}
J_VECTOR = sum(1 << SLOT[a] for a in J)


def bits(a):
    return [i for i in BITS if i & a]


def swap(a):
    return ((a & 341) << 1) | ((a & 682) >> 1)


def q(a):
    return (a & (a >> 1) & 341).bit_count() % 2


def moment(points, a):
    return sum(v & a == a for v in points)


def data(E):
    """Return the fixed quartic, required trace and fixed AC polar coefficients."""
    d = reduce(xor, (x for x in E if q(x)), 0)
    T = tuple(x ^ d for x in E)

    def m(a):
        return moment(T, a) % 2

    def vector(a):
        return reduce(xor, (x for x in T if x & a == a), 0)

    def signed(a):
        return sum(1 - 2 * q(x) for x in E if x & a == a)

    fixed = set()
    for I in QUARTICS:
        singles = bits(I)
        splits = [(a, I ^ a) for a in PAIRS if a & I == a and a < (I ^ a)]
        inside = [p for p in J if p & I == p]

        # Unordered pairs, using the terms independent of the second-moment lift.
        n = sum(2 * bool(i & d) * m(I ^ i) for i in singles)
        n += sum(m(a) * m(b) for a, b in splits)
        n -= 2 * sum(m(i | j) * m(I ^ j)
                     for i in singles for j in singles if i != j)
        n -= 2 * sum((swap(vector(a)) & vector(b)).bit_count() for a, b in splits)

        # Multiplication by the quadratic sign uses idempotent variables.
        # The last sum includes overlaps of one paired monomial with a triple.
        c = -8 * n + 16 * signed(I)
        if I in J2:
            c += 4 * (signed(0) + 16)
        c -= 8 * sum(signed(I ^ p) for p in inside)
        c += 16 * sum(moment(E, I ^ i) for p in inside for i in bits(p))
        if c % 16:
            raise ArithmeticError("nonintegral quartic coefficient")
        if c % 32:
            fixed.add(I)

    tau = sum(m(a) * m(swap(a)) for a in TRIPLES if a < swap(a))
    constant = 4 * q(d) - 10 + 4 * tau + signed(0) + 16
    if constant % 4:
        raise ArithmeticError("nonintegral trace constraint")
    trace = (constant // 4) % 2
    polar = {}
    for a in PAIRS:
        e = moment(E, a) - 3 * (a in J)
        if e % 2:
            raise ArithmeticError("unexpected second moment")
        polar[a] = (e // 2 + (a in J) * (1 + (a & d).bit_count())) % 2
    return fixed, trace, polar


def dual(P):
    """Sum the duals of all disjoint unordered pairs of quartic monomials."""
    ans = 0
    for a, b in combinations(P, 2):
        if not a & b:
            ans ^= 1 << SLOT[FULL ^ a ^ b]
    return ans


def solve(columns, rhs):
    """Binary column elimination, retaining a witness and a kernel basis."""
    pivots = {}
    kernel = []
    for i, col in enumerate(columns):
        witness = 1 << i
        while col:
            lead = col.bit_length()
            if lead not in pivots:
                pivots[lead] = col, witness
                break
            v, w = pivots[lead]
            col ^= v
            witness ^= w
        else:
            kernel.append(witness)
    solution = 0
    while rhs:
        lead = rhs.bit_length()
        if lead not in pivots:
            return None
        v, w = pivots[lead]
        rhs ^= v
        solution ^= w
    return solution, kernel


def constraints(P, trace):
    # Each lift variable adds all quartics formed by adjoining a disjoint
    # hyperbolic pair. Products of two such changes vanish in the polar form
    # of dual, since the two disjoint hyperbolic pairs can be exchanged.
    base = dual(P)
    columns = []
    for a in PAIRS:
        change = {a | p for p in J if not a & p}
        column = dual(P ^ change) ^ base
        columns.append((column << 1) | int(a in J))
    rhs = ((J_VECTOR ^ base) << 1) | trace
    return solve(columns, rhs)


def partitions(I):
    """Partition nine (or fewer) coordinates into unordered triples."""
    if not I:
        yield ()
        return
    first = I & -I
    for pair in PAIRS:
        if pair & I == pair and not pair & first:
            triple = pair | first
            for rest in partitions(I ^ triple):
                yield (triple,) + rest


PARTITIONS = {i: tuple(partitions(FULL ^ i)) for i in BITS}


def contraction(polynomial, i, j=0):
    """Evaluate AC parity at the coordinate direction i or the sum i+j."""
    def coeff(triple):
        value = polynomial[i | triple]
        if j and not j & triple:
            value ^= polynomial[j | triple]
        return value

    value = 0
    for a, b, c in PARTITIONS[i]:
        value ^= coeff(a) & coeff(b) & coeff(c)
    return value


def discrepancies(P, polar, solution, kernel):
    """Identify coordinates of constant AC disagreement on the solution space."""
    # Each bit of a packed word corresponds to one parameter vector of
    # weight at most 3. This determines every Boolean polynomial of degree
    # at most 3, in particular every autocorrelation discrepancy.
    samples = [solution ^ reduce(xor, subset, 0)
               for k in range(4) for subset in combinations(kernel, k)]
    ones = (1 << len(samples)) - 1
    lift = {a: sum(((s >> SLOT[a]) & 1) << k for k, s in enumerate(samples))
            for a in PAIRS}
    polynomial = {}
    for I in QUARTICS:
        coeff = ones if I in P else 0
        for p in J:
            if p & I == p:
                coeff ^= lift[I ^ p]
        polynomial[I] = coeff
    single = {i: contraction(polynomial, i) for i in BITS}
    failures = []
    for a in PAIRS:
        i, j = bits(a)
        actual = single[i] ^ single[j] ^ contraction(polynomial, i, j)
        required = lift[a] ^ (ones if polar[a] else 0)
        if actual ^ required == ones:
            failures.append(a)
    return len(samples), tuple(sorted(failures))


# Each entry is the expected dimension at t=0 and t=1. None denotes an
# inconsistent linear system. A dimension alone gives no exclusion.
EXPECTED = {3: (None, 10), 4: (14, 14), 9: (24, None),
            10: (None, 16), 15: (16, None), 18: (None, 20)}


def check(index, E):
    """Verify both values of t. Return the dimension, sample count and failures."""
    E = tuple(map(int, E))
    if index not in EXPECTED or len(E) != 16 or len(set(E)) != 16:
        raise ValueError("expected one of the six indexed sixteen-point models")
    if not all(0 <= x <= FULL for x in E):
        raise ValueError("points must be ten-bit integers")
    fixed, trace, polar = data(E)
    results = []
    for t, expected in enumerate(EXPECTED[index]):
        P = fixed ^ (J2 if t else set())
        affine = constraints(P, trace)
        if affine is None:
            if expected is not None:
                raise AssertionError("unexpected inconsistent system")
            results.append(None)
            print(f"{index:2d} {t}  inconsistent")
            continue
        solution, kernel = affine
        count, failures = discrepancies(P, polar, solution, kernel)
        if len(kernel) != expected or set(failures) != J:
            raise AssertionError("exclusion failed or output changed")
        results.append((len(kernel), count, failures))
        print(f"{index:2d} {t}  {len(kernel):2d}  {count:4d}  {failures}")
    return tuple(results)


def main(index, E):
    return check(index, E)
