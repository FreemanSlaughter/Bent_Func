"""Check the data and margins in the last three cases of uvsix.md."""
from fractions import Fraction as F
import sys
rows=[list(map(int,line.split())) for line in sys.stdin if line.startswith('0 ')]
assert len(rows)==14
cap=F(3128,28)
assert [0,2,36288,19944,3,21,21,3,3,21,21] in rows
assert [0,0,39312,16688,3,21,21,21,21,21,21] in rows
assert [0,2,38304,17136,3,30,30,12,12,21,21] in rows
# The six-bit polar of Q consists of three pairs. A rank-four form
# complementary to a single pair can be taken to be the first two.
def word(bits):
    return sum(((bits(x)&1)<<x) for x in range(64))
aff=[word(lambda x: (m&x).bit_count()+(m>>6)) for m in range(128)]
q=word(lambda x: (x&(x>>1)&21).bit_count())
r=word(lambda x: (x&(x>>1)&5).bit_count())
s=q^r
assert [min((p^u).bit_count() for u in aff) for p in [q,r,s]]==[28,24,16]
def zeros(p,t,nonzero=False):
    return max(64-((p^u)|(t^v)).bit_count() for u in aff for v in aff if not nonzero or u)
assert [zeros(q,r),zeros(q,s)]==[30,30]
assert 72+17+F(12,4)+16+F(2*(4+4),4)>cap
assert [zeros(0,r),zeros(0,s)]==[40,48]
assert zeros(0,r,True)==24 and zeros(0,s,True)==32
a=6+F(128,72)
b=4+F(96,72)
assert cap-78-20-a-b==F(304,504)
assert 78+20+min(10+b,a+8,a+b+F(3*8,14),a+b+4)>cap
assert zeros(0,q,True)==20
assert 76+14+20+min(2,F(8,4),4)>cap
print("Residual rank six, last three rows: affine counts and strict cost comparisons verified.")
