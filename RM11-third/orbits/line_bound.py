"""Local bounds at one Walsh frequency on five fixed bits."""
from itertools import combinations_with_replacement

energy = [0] * 10
rows = [0] * 10
for a in range(-32, 33, 2):
    for b in range(-12, 13, 2):
        if abs(a + 7*b) > 54:
            continue
        domain = [x for x in range(-12, 13, 2) if abs(a - b + 8*x) <= 54]
        for values in combinations_with_replacement(domain, 9):
            if sum(values) != b:
                continue
            t = sum(x % 4 == 2 for x in values)
            rows[t] += 1
            energy[t] = max(energy[t], sum(x*x for x in values))
            if t == 0:
                assert sum(x*x for x in values if abs(x) >= 8) <= 192
            if t >= 8:
                high = sum(abs(x) == 10 for x in values)
                assert high <= 2
                if high:
                    assert abs(a) >= (18 if t == 8 else 16)
print("rows", rows)
print("energy", energy)
assert all(x < 288 for x in energy[1:8])
