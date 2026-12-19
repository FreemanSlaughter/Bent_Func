"""Exact integer checks for the distance-23 exclusion at the three KY products."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")

import sys
if len(sys.argv)==1:
    from subprocess import run
    for seed in ('1','2','3'):
        run([sys.executable, __file__, seed], check=True)
    sys.exit(0)
which = int(sys.argv[1])
print('Seed', which, flush=True)
SEED = int([
    '68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DBB75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12',
    '125425D30A398F36508C06817BEE122E250D973314F976AED58A3EA9120DA4FE0E4D4575C42DD0426365EBA7FC5F45BE9B2F336981B5E1863618F49474F6FE00',
    '3740B6A118A1E19642A85E2B7E2F3C3CB65FA0D95EC9DB1EA92BDB3666185AE0087F5FE6E0757106A12FC918754C40E8A1BCCB7A714032A8961456E066E8A801'][which-1],16)
X = range(512)
F = [1-2*((SEED >> x) & 1) for x in X]
H = [[1-2*((x & u).bit_count() % 2) for x in X] for u in X]
A = [[a*b for a, b in zip(row, F)] for row in H]
s = list(map(sum, A))
assert F[146] == -1 and max(map(abs, s)) == 28 and all(x % 8 == 4 for x in s)

def dot(a, b):
    return sum(i*j for i, j in zip(a, b))

def certificate(name):
    y = [int(t) for t in Path(__file__).with_name(name+'.txt').read_text().split()]
    assert len(y) == 512 and dot(s, y) == 28*sum(map(abs, y))
    v = [dot(row, y) for row in zip(*A)]
    return y, v, max(v)

z, v, U = certificate('balanced'+str(which))
T = sum(map(abs, z))
R = [u for u in X if z[u]]
assert 3*T > 14*U > 0
assert all(s[u] == 28*H[u][146] for u in R)
specials = [x for x in X if 2*T+v[x] <= 9*U]
assert max(abs(v[x]) for x in X if x != 146) == U
slack = 25*U-5*T
C = [x for x in X if U-v[x] <= slack]
assert 0 <= slack <= 160 and min(abs(z[u]) for u in R) > slack
assert 146 not in C
print('T, U, slack, rows, columns', T, U, slack, len(R), len(C))

# Negative exceptional directions correspond to M c = 5 + 2 M_x.
negative = [x for x in X if x != 146 and 23*U >= 5*T+2*v[x]]
# Solve M b = lambda*1 modulo p with M[u,x] = chi_146(u)*A[u,x].
p = 1009
M = [[H[u][146]*A[u][x] for x in C]+[5+2*H[u][146]*A[u][x] for x in negative]+[1] for u in R]
pivot = []
for j in range(len(C)):
    k = len(pivot)
    r = next((i for i in range(k, len(M)) if M[i][j] % p), None)
    if r is None:
        continue
    M[k], M[r] = M[r], M[k]
    a = pow(M[k][j], -1, p)
    M[k] = [q*a % p for q in M[k]]
    for i, row in enumerate(M):
        if i != k and row[j]:
            M[i] = [(e-row[j]*q) % p for e, q in zip(row, M[k])]
    pivot.append(j)
assert all(r[-1] == 0 for r in M[len(pivot):])
free = [i for i in range(len(C)) if i not in pivot]
assert len(free) == 5
live = set(free)
for j, row in zip(pivot, M):
    if row[-1] or any(row[i] for i in free):
        live.add(j)
D = sorted(C[j] for j in live)
assert len(D) == 15
print('Rank modulo', p, len(pivot), 'possible support', D)

def ten_changes():
    for vals in product(range(4), repeat=len(free)):
        b = dict(zip(free, vals))
        for j, row in zip(pivot, M):
            b[j] = (2*row[-1]-sum(b[i]*row[i] for i in free)) % p
        if max(b.values()) <= 3 and sum(b.values()) == 10:
            yield [C[i] for i in sorted(b) for _ in range(b[i])]

def peak(indices):
    return max(abs(t-sum(row[x] for x in indices)) for t, row in zip(s, A))

ten = Counter(peak(seq) for seq in ten_changes())
assert min(ten) > 26
print('Ten changes allowing multiplicity three, peaks', sorted(ten.items()))

# Nine changes must have Ac = chi_146 mod 4. Test all such ternary c on D.
def nine_changes():
    for k in range(1, 10, 2):
        for singles in combinations(D, k):
            t, sign = 0, 1
            for i in singles:
                t ^= i
                sign *= F[i]
            if t == 146 and sign == 1:
                rest = [x for x in D if x not in singles]
                for twice in combinations(rest, (9-k)//2):
                    yield singles+twice+twice

def exceeds(indices):
    return any(abs(t-sum(row[x] for x in indices)) > 27 for t, row in zip(s, A))

count = 0
for seq in nine_changes():
    assert exceeds(seq)
    count += 1
assert count > 0
print('Nine-change candidates on the restricted support', count, 'all excluded')

# The additional dual applies when the residue of a_0 is identically zero.
y, _, V = certificate('aligned'+str(which))
W = sum((6-3*H[u][146]*(1 if s[u]>0 else -1))*abs(y[u]) for u in X)
assert W > 23*V > 0
print('Second dual numerator and denominator', W, V)
dist = [(23-b-c-d, b, c, d) for b in range(24) for c in range(b,24,2)
        for d in range(c,24,2) if b+c >= 12 and b+23-b-c-d >= 9]
assert sorted(dist) == [(2,7,7,7), (3,6,6,8), (4,5,7,7), (5,6,6,6)]
print('Distributions', sorted(dist))
for x in specials:
    special = list(map(int, Path(__file__).with_name(f'odd{which}-{x}.txt').read_text().split()))
    B = max(dot(special, col) for col in zip(*A))
    E = sum(q*(t+row[x])-26*abs(q) for q,t,row in zip(special,s,A))
    assert len(special) == 512 and E > (7 if x == 146 else 9)*B > 0
    print('Odd-pair direction, numerator and denominator', x, E, B)

for k, x in enumerate(negative, len(C)):
    if any(r[k] for r in M[len(pivot):]):
        print('Direction', x, 'inconsistent modulo', p)
        continue
    accepted = 0
    for vals in product(range(5), repeat=len(free)):
        b = dict(zip(free, vals))
        for j, row in zip(pivot, M):
            b[j] = (row[k]-sum(b[i]*row[i] for i in free)) % p
        if max(b.values()) <= 4 and sum(b.values()) == 23:
            accepted += 1
            seq = [C[i] for i in b for _ in range(b[i])]
            assert any(abs(t) == 28 and t*sum(row[i] for i in seq) < 2*28
                       for t,row in zip(s,A))
    print('Direction', x, 'candidate totals', accepted, 'all excluded by peak rows')
