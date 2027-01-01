"""Read check_fulljoint output. Test every quartic cancellation left in row 17."""
from itertools import product
import sys

rows = set()
nlines = 0
for line in sys.stdin:
    if not line.startswith('left '):
        continue
    P, R, S, row, B0, C0, k, L, sigma, e, i, j, n, w, w1, J, x, p, total = map(int, line.split()[1:])
    assert (row, P, R, S, B0, C0) == (17, 2, 8, 64, 4, 8)
    assert (k, L, sigma, J, x, p, total) == (0, 1, 0, 38808, 0, 8496, 55368)
    assert J + 16*504 + p == total
    tau = 1 ^ e
    # W_1 = w + U_b + B and V_c = U_b since k=0.
    rows.add((tau, i ^ 4, j ^ 8, w1 ^ w ^ 8 ^ (tau*2), n ^ (4*e), w ^ (8*e)))
    nlines += 1
assert nlines == 64 and rows == set(product(range(2), repeat=6))

# Compute ANFs directly from seven-variable truth tables (packed in integers).
basis = [sum(1 << x for x in range(128) if x & (1 << j)) for j in range(7)]
A, Y, B, C, D, b, c = basis
lin = [sum(((m & x).bit_count() % 2) << x for x in range(128)) for m in range(32)]
high = sum(1 << x for x in range(128) if x.bit_count() >= 4)
def anf(f):
    for j, mask in enumerate(basis):
        f ^= (f << (1 << j)) & mask
    return f

pair = (b & B) ^ (c & C)
divided = ((A & Y) & pair) ^ (b & B & c & C)
tests = cancelled = 0
for tau, alpha, rho, gamma, mu, nu in product(range(2), repeat=6):
    cross = B ^ C ^ (Y*tau) ^ (A*gamma)
    V = (A & B) ^ (b & (B ^ (A*alpha))) ^ (c & cross) ^ ((b & c)*mu)
    U = (A & C) ^ (c & (C ^ (A*rho))) ^ (b & cross) ^ ((b & c)*nu)
    for d in (D, D ^ B, D ^ C, D ^ B ^ C):
        q = (A & Y) ^ pair ^ d
        for f, g, r in product(lin, lin, range(2)):
            tests += 1
            lam = (A & pair) ^ (A & D) ^ (b & f) ^ (c & g) ^ ((b & c)*r)
            if anf(divided ^ (V & U) ^ (q & lam)) & high:
                continue
            cancelled += 1
            assert d == D and r == 0
            assert (f ^ (B*tau)) in (0, A) and (g ^ (C*tau)) in (0, A)
            # Substitute A=tau. All omitted terms of lambda are affine.
            sect = sum(((lam >> (x | tau)) & 1) << x for x in range(0, 128, 2))
            coeff = anf(sect | (sect << 1))
            assert all(m.bit_count() <= 1 for m in range(128) if (coeff >> m) & 1)
budget = 56304 - 55368
assert 126*8 > budget
charge = 7*(7*64 - 128)
assert charge > budget and tests == 524288 and cancelled == 64
print('Row 17, slope assignments', nlines, 'quartic tests', tests, 'cancellations', cancelled)
print('Each cancellation forces an affine restriction. Extra cost >=', charge, 'allowance', budget)
