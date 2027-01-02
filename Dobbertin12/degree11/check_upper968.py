"""Arithmetic in upper968.md. Run with Python assertions enabled."""


def even_floor(w, b):
    """Smallest even d0 with d0 >= 1 + 7w/16 + 3b/4."""
    return 2 * ((16 + 7*w + 12*b + 31)//32)


for w in range(976, 1017, 8):
    z = even_floor(w, 0)
    assert z >= 428
    assert 480-z <= 52 and 416*8 - 7*z <= 52*8
    # Check the Fourier bound by replacing sqrt(128) with 12.
    assert 128 < 12**2 and 16*(12 + 16)-32 < z
    assert 16*(416-36)-14*z <= 88
    a, u = even_floor(w, 10), even_floor(w, 4)
    assert a >= 436 and u >= 432
    co, ce = (448*8-7*a)//12 * 2, (448*8-7*u)//12 * 2
    assert co <= 88 and ce <= 92
    print(w, "minimum defects", z, a, u, "even ceilings on c, odd and p=512", co, ce)

# Twice each restricted coefficient in units of 32.
for i in range(65):
    for j in range(65):
        if (i ^ j) & 1:
            continue
        if i % 2 == j % 2 == 0 and (i-j) % 4 == 0:
            assert 4*max(i, j) <= 4*i + j*j
        x = (i+j)//2
        for active in (0, 1):
            delta = x*x + 4*active - (x % 2) - 4*active*x
            assert delta >= 0
            if i >= 8:
                assert 16*delta >= 3*(i//2)**2
            if i % 2 == 0:
                v = i//2
                assert 4*delta >= 3*(v*v-3*v)
assert 3*(1024-4*128) > 16*88 and 3*(1024-3*256) > 4*88
for s in range(7, 10):
    for t in range(s+1, 11):
        if t-s < 4 and 11-t > t-s:
            continue
        assert t+2*s >= 23
assert 2*(12+23) > 68
assert 88**2 + 7*56**2 + 2040*8**2 < 2048*80
assert (4096+4*1024-512)//4 == 1920
assert 1920//4-32 < 432+60
assert 4*512*2**2 < 1024*32
assert 4*(9*12**2 + 1015*4**2) < 2048*64
print("All upper-bound comparisons passed.")

# Additional type bounds. Reuse the checked certificate at rank six.
from ast import literal_eval
from pathlib import Path
import json
import nineup_check as old
proof = json.loads(Path(old.__file__).with_name("nineup.json").read_text())["odd-80-3"]
ctx = ("odd", 80, 3)
assert old.check(ctx, proof)*308 == 4*74576 and proof[0] == 308
for state in old.states("odd"):
    if state[0] == 'a' and abs(state[1]) == 4:
        a = sum(old.row(literal_eval(key), state, ctx)[0]*mult for key, mult in proof[1].items())
        assert a >= 528
assert 308*960+528*8 > 4*74576
assert even_floor(960, 6) >= 426 and 8*432-7*426 < 8*60
assert even_floor(960, 10) >= 430 and 8*448-7*430 < 6*96
assert even_floor(968, 4) >= 428 and 8*448-7*428 < 6*100
assert 24*2+128 <= 256
assert 94**2 + 7*62**2 + 256*14**2 + (2040-256)*6**2 < 2048*80
print("Rank-six certificate and strengthened type bounds passed.")
