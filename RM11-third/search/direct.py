"""Stand-alone direct check of word996.hex, independent of the search and FFT."""
from collections import Counter
from pathlib import Path
word = Path(__file__).with_name('word996.hex').read_text().strip()
assert len(word) == 512
bits = int(word,16)
X = range(2048)
F = [1-2*((bits>>x)&1) for x in X]
W = [sum(value * (1-2*((x&u).bit_count()&1)) for x,value in enumerate(F)) for u in X]
hist = Counter(map(abs,W))
assert hist == {8:120,24:184,40:904,56:840}
assert sum(v*v for v in W)==2048**2
# A derivative is affine exactly when it is a signed character. Such a
# character can be reconstructed from its value at zero and the units.
for t in range(1,2048):
    d = [F[x]*F[x^t] for x in X]
    mask = sum((d[1<<j]!=d[0])<<j for j in range(11))
    assert any(d[x]*d[0] != 1-2*((mask&x).bit_count()&1) for x in X)
print('Direct spectrum',sorted(hist.items()))
print('Nonlinearity',1024-max(hist)//2,'nonzero affine derivatives',0)
