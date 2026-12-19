"""Independent checks for the nine-flat note. No search for a twelve-bit optimum."""
from itertools import product
from collections import Counter

def transform(values):
    w = list(values)
    i = 1
    while i < len(w):
        for j in range(len(w)):
            if j & i:
                continue
            a, b = w[j], w[j+i]
            w[j], w[j+i] = a+b, a-b
        i *= 2
    return w

def extend(s):
    q = len(s)
    return [(-1)**((x & y).bit_count()) if y else s[x] for y in range(q) for x in range(q)]

def example():
    s = [1 if x.bit_count() < 2 else -1 for x in range(8)]
    for p in (4, 12, 76):
        w = transform(s)
        assert w[0] == 0 and max(map(abs, w)) == p
        print(len(s), "signs, peak", p)
        if p < 76:
            s = extend(s)
    # Nine-flat x in F2^6, y supported on its first three coordinates.
    b = [(-1)**((x & y).bit_count()) for y in range(64) for x in range(64)]
    assert s[512:] == b[512:]
    assert set(map(abs, transform(b))) == {64}
    assert Counter(map(abs, transform(b[:512]))) == {64:64,0:448}
    assert transform(s[:512])[0] == 0
    print("Nine-flat example nonlinearity", 2048 - max(map(abs,w))//2)

def rows():
    for s in product((-1,1), repeat=8):
        r = [i//2 for i in transform(s)]
        assert sum(i*i for i in r) == 16 and len({i % 2 for i in r}) == 1
        if abs(r[0]) == 1:
            assert sorted(map(abs,r[1:])) == [1]*6 + [3]
    print("All 256 row transforms verified.")

def round_check():
    # n_i positive or negative sites losing i units. Record possible
    # (loss, total absolute error, signed sum of rounded signs, actual
    # sum, largest positive-site loss). Only the final rounding is tested.
    states = {(0,0,0,0,0)}
    for _ in range(16):
        states = {(d + k*(8-k),e+k,t+s,a+(4-k)*s,max(j,k if s==1 else 0))
                  for d,e,t,a,j in states for s in (-1,1) for k in range(5)
                  if d + k*(8-k) <= 48}
    for limit,cap,dc in [(44,20,2),(48,16,0)]:
        exceptions = set()
        for d,e,t,a,j in states:
            if d>limit or abs(a)>dc or t<0:
                continue
            assert t in (0,2)
            error = e if not t else e+8-2*j
            if error+cap>=32:
                exceptions.add((d,e,t,a,j))
        assert exceptions == ({(42,6,2,2,1)} if limit==44 else set())
        print("Four-bit loss cap",limit,"exceptional profiles",sorted(exceptions))
    assert 36+6*16 > 16*6

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions are required.")
    rows()
    round_check()
    example()
