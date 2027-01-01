"""Possible matrix images when all F layers have rank two."""
from check_mixedfactor6 import spaces,span,label

rows = set()
for d in range(6):
    for S in spaces(5,d):
        A=span(S)
        images={''.join(sorted(label(v^u) for u in A)) for v in range(32)}
        if 'A'*(1<<d) in images:
            rows.update((d,j) for j in images)
print(sorted(rows))
assert {j for d,j in rows if 4*sum(3+'0ABC'.index(c) for c in j) < 19*(1<<d)}=={'0','0B','0BBB','A','AA','AAAA'}
