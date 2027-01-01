"""Direction prices for check_b8pure.cpp, from the 207 flat orbits."""
from check_j8 import enums, cost, span
from collections import Counter
prices={}
for r,xx,m in enums():
    if len(span([q^xx[0] for q in xx]))<8:
        continue
    key=int(''.join(map(str,sorted(Counter(xx).values()))))
    row=prices.setdefault(key,[128]*3)
    row[r]=min(row[r],cost(m))
assert [min(a) for a in zip(*prices.values())]==[44,58,64]
expect={11116:44,11125:58,11134:58,2224:72,111124:68,11233:70,
        111223:70,11111113:82,22222:76,1111222:80}
assert {k:min(v) for k,v in prices.items()}==expect
print('Seven-flat lower bounds by profile and y rank',sorted(prices.items()))
