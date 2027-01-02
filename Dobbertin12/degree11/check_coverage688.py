"""Cross-check the published weight-688 tables. This does not rerun the searches."""
from collections import Counter
from pathlib import Path

assert __debug__
HERE = Path(__file__).resolve().parent


def lines(name):
    return [s.split() for s in (HERE / name).read_text().splitlines() if s]


def numbers(name, start=0):
    return [list(map(int, row)) for row in lines(name)[start:]]


census = lines('census688_checks.txt')
models = {tag: (int(m), int(d)) for tag, m, d in census[1:90]}
assert census[-1] == ['distinct', 'classes', '89'] and len(models) == 89
covered = set()


def enter(tag, dims):
    assert tag in models and tag not in covered and models[tag][1] in dims, tag
    covered.add(tag)


for row in lines('p688ten_checks.txt'):
    if row[0] != 'Model':
        assert row[-1] == '0'
        enter(row[0], [10])
for j, masks, extensions, exact, left in numbers('pencil11_688_checks.txt'):
    assert masks and extensions and exact == left == 0
    enter(f'P{j:02d}', [11])
assert len(covered) == 22

for j, total, spectral, pairs, moment, incidence, derivative in numbers('phase_tri688_checks.txt'):
    assert total >= spectral >= pairs == moment + incidence + derivative
    enter(f't{j}', [9, 10, 11])
for j in [3, 4, 15, 16, 17]:  # transfers verified in transfer_tri688.py
    enter(f't{j}', [9, 10, 11])
assert len(covered) == 40

for row in lines('nine688_checks.txt')[1:]:
    enter(row[0], [9])
    flag, total, spectral, pairs, moment, puncture, derivative, left = map(int, row[1:])
    assert total >= spectral >= pairs >= moment >= puncture >= derivative >= left == 0
for row in lines('h10_688_checks.txt'):
    if row[-2] == 'left':
        assert row[-1] == '0'
        enter('n'+row[0], [10])
assert len(covered) == 68

held = Counter(j for j, g, b, e in numbers('b688_remaining.txt'))
assert held[9] == 25 and held[26] == 15
assert set(held) == {6, 7, 8, 9, 19, 20, 22, 23, 26, 27, 28, 29}
for row in numbers('b688_checks.txt', 1):
    j, flag, mode, total, spectral, stage, pairs, *checks, left, slack = row
    enter(f'b{j}', [9] if j == 30 else [10, 11])
    assert len(checks) == 8 and total >= spectral >= pairs == sum(checks) + left
    assert left == held[j]
assert covered == set(models)
assert sum(held.values()) == 16959
print('All 89 models accounted for exactly once.')
print('Boundary records passed to the final checks:', sum(held.values()))
