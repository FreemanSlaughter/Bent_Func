"""Direct integer check of the last ten-variable fiber and kernel counts."""
from collections import Counter
def dot(x,y): return (x&y).bit_count()%2
def phase(b):
    return sum(1<<i for i in range(5) if b>>i&1 and dot(b,(1<<i)-1))
supp=[]
for b in range(32):
    row=[a for a in range(32) if ((a&b).bit_count()//2+dot(a,phase(b)))%2]
    assert len(row)==[0,0,8,8,12,12][b.bit_count()]
    supp.extend((a,b) for a in row)
assert len(supp)==232
hist=Counter(sum((-1)**dot(a^x,b^y) for a,b in supp)
             for x in range(32) for y in range(32))
assert hist=={-100:12,-4:220,12:792}
print(hist)
