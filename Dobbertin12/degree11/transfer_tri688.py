"""Verify common cubic parts, unique section normals and the 49 reference cuts."""
import subprocess
import numpy as np
from check_high640 import anf, wh
from check_triples688 import model
from check_triples672 import model as prior
from check_class656hi import triple_model

for i,t,s in [(3,prior(9),1), (4,prior(10),3), (17,triple_model(2),0),
              (15,model(14),0), (16,model(14),0)]:
    x = np.arange(len(t))
    b = model(i)
    assert len(t) == len(b)
    assert np.array_equal(t[(x & 64)==0], b[(x & 64)==0])
    assert all(j.bit_count() <= 2 and j & 64 for j in anf(b ^ t[x ^ ((x >> 6 & 1)*s)]))
    f = abs(wh(1-2*t))
    assert list(np.flatnonzero(f == f[1:].max())) == [64]
    w = 2048 * int(t.sum()) // len(t)
    assert w <= 688
    inp = ' '.join(map(str, [len(t).bit_length()-1, len(anf(t)), *anf(t)]))
    p = subprocess.run(['./cuts',str(w)], input=inp+'\n', capture_output=True, text=True, check=True)
    assert sorted(tuple(map(int,l.split())) for l in p.stdout.splitlines()) == [
        (j,k,64,3) for j in range(1,8) for k in range(8,64,8)]
    print('Model',i,'reference weight',w,'u-shear mask',s,'primary cuts',49)

# Explicit examples of the heavier weights to which the uniform result applies.
from check_triples640 import p, A, word
for w,d,terms in [
    (704,(1,),[0,6,12,18]),
    (720,(1,),[0,8]),
    (736,(1,),[6]),
    (752,(1,),[8]),
    (768,(1,),[6,12,18]),
    (784,(1,),[0]),
    (800,(1,),[4,6,10]),
    (816,(),[0,2,8,9,18]),
    (832,(1,),[2,4,6]),
    (848,(),[1,8,9]),
    (880,(),[0]),
]:
    Q = sum(((p&m)==m).astype(int) for m in terms)%2
    T = word(1,d,A^Q)
    assert T.sum() == w and abs(wh(1-2*T))[1:].max() == 2*w-896
    print('Additional weight',w,'slopes',d,'correction',terms)
