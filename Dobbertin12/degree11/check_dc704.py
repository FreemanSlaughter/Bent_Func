"""Verify the finite checks in dc704.md. Run via verify_dc704.sh."""
from itertools import product
from pathlib import Path
from subprocess import check_output
from sys import argv

assert __debug__
_, ranks, flats = argv

for a, b in product(range(-7, 10, 4), repeat=2):
    g = sum(v in (-3, 5) for v in (a, b))
    d = g % 2
    s, t = a + b, a - b
    assert 8*s*s + 7*t*t - 32*s + 768*g <= 2016
    assert 7*s*s + 8*t*t - 12*s + 736*g - 16*d <= 2052
    assert 7*s*s + 8*t*t - 12*(-1)**d*s + 384*g <= 2052
print("All 25 pairs satisfy the three local inequalities.")

for name, expected in [('high', 24), ('boundary', 109)]:
    data = Path(name + '704_models.txt').read_text()
    models = {}
    for idx, line in enumerate(data.splitlines()):
        n, *monomials = map(int, line.split())
        if n == 10:
            assert all(0 <= m < 1024 and m.bit_count() <= 3 for m in monomials)
            models[idx] = monomials
    assert len(models) == expected
    out = check_output([ranks], input=data, text=True)
    rows = [tuple(map(int, line.split())) for line in out.splitlines()]
    assert len(rows) == expected * 1023
    assert {(m, h) for m, h, *_ in rows} == set(product(models, range(1, 1024)))
    mu = min(row[3] for row in rows)
    print(name, len(models), "cores,", len(rows), "slopes, minimum distance bound", mu)
    if name == 'high':
        assert mu >= 136
        assert all(144 <= w <= 208 for _, _, w, _, _ in rows)
        even = [(x, r) for _, _, w, x, r in rows if w % 8 == 0]
        assert min(r for x, r in even) >= 3
        assert min(x + 4*(1+r) for x, r in even) >= 160
        assert len({m for m, _, w, _, _ in rows if w % 8}) == 18
        print("All high even slopes satisfy r >= 3 and mu + 4(1+r) >= 160.")
    else:
        assert mu >= 96
        for idx, word in models.items():
            inp = ' '.join(map(str, [10, len(word)] + word)) + '\n'
            assert not check_output([flats], input=inp, text=True), idx
        print("No boundary seven-flat has fewer than 24 inactive points.")
