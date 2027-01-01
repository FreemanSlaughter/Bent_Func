"""Compare two enumerations in the coarser coordinates of check_mv8."""
import sys
from check_mv8 import main

lines = [line.split() for line in sys.stdin]
assert all(len(row) == 11 and row[0] in ('0', '1') for row in lines)
for offset, original, remaining, fine in [(0, 400, 27, 70), (1, 273, 24, 27)]:
    before = {row[4:] for row in main(1, 3, 1, offset, 0)}
    after = set()
    n = 0
    for row in lines:
        if int(row[0]) != offset:
            continue
        n += 1
        pairs = [tuple(map(int, entry[:2])) for entry in row[4:]]
        j = tuple(sorted(pairs[1:3])) if offset else (pairs[0],)
        after.add((int(row[1]), (pairs[0],), j, tuple(sorted(pairs + [(0, 3)]))))
    print('J offset', offset, 'initial', len(before), 'projected', len(after),
          'detailed', n, 'outside the old list', len(after - before))
    assert after <= before
    assert (len(before), len(after), n) == (original, remaining, fine)
