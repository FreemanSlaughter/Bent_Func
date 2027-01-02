"""Check global moments and combine the phase and volume bounds at weight 728."""
from pathlib import Path
import sys
from check_full704 import X, gram

if not __debug__:
    raise RuntimeError("Assertions required")


def defect(b):
    return 2 * ((1278 + 3 * b + 7) // 8)


models = Path('net728_models.txt').read_text().splitlines()
volume_rows = sys.stdin.read().splitlines()
assert len(models) == len(volume_rows) == 20
print('index r h beta D0 Dmax volume before/after wt24 b D')
for i, (row, volumes) in enumerate(zip(models, volume_rows)):
    n, *masks = map(int, row.split())
    assert n == 11 and all(a >> 8 and a.bit_count() <= 3 for a in masks)
    z = sum(((X & a) == a).astype(int) for a in masks)
    assert (z & 1).sum() == 728
    r, h, beta, _ = gram(z & 1, z >> 1 & 1)
    rank, before, after, extra = map(int, volumes.split())
    assert rank == r and 4 <= r <= 8
    D0 = defect(beta)
    assert D0 >= 328
    if D0 <= 336 - r:
        assert r == 8
        assert 3 * 192 > 1920 - 7 * D0 // 2 - 960 // 4
    assert extra == (324 if i in (9,10) else 0)
    b = min(24 + beta + 2 * bool(extra), 16 + max(beta, after))
    print(i, r, h, beta, D0, 336-r, before, after, extra, b, defect(b))
