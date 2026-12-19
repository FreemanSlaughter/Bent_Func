"""Check both representatives, in both encodings, against the masks."""
from collections import Counter
from pathlib import Path
from verify_catalog import truth
from verify import transform

def check(name, pair, histogram):
    root = Path(__file__).resolve().parent
    F = truth(*pair)
    bits = [(1-s)//2 for s in F]
    assert sum(bits)==1032 and len(bits)==2048
    binary = ''.join(str(b) for b in bits)
    assert binary==''.join((root/(name+'-bits.txt')).read_text().split())
    assert format(int(binary[::-1],2),'0512x')==(root/(name+'.hex')).read_text().strip()
    w = transform(F)
    assert Counter(w)==dict(zip([-48,-16,16,48],histogram))
    for i in range(11):
        for x in range(2048):
            if (x>>i)&1:
                bits[x] ^= bits[x^(1<<i)]
    degree = max(i.bit_count() for i,b in enumerate(bits) if b)
    assert degree==7
    print(name, 'weight 1032, degree', degree, 'Walsh histogram', sorted(Counter(w).items()))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check('word1000', (694,245250177), [882,106,150,910])
    check('word1000-alt', (1960,102583039), [868,148,108,924])
