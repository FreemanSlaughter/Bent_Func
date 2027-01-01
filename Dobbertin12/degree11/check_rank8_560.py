"""Rank-eight varying radical, weight 560. Uses the standard Gram routines."""
from check_r10pairs import Q, forms, hr, sq, gram, mul, rank

ranks = set()
all_forms = 0
for p in forms():
    all_forms += 1
    if hr(p) == 4 and gram(tuple(sorted(mul(sq(Q), p)))) <= 40:
        ranks.add(2*hr(set(p)^set(Q)))
assert all_forms == 512 and ranks == {2}

q = lambda x: (x.bit_count() >> 1) & 1
b = lambda x: 1 ^ int(x.bit_count()%4 == 3) ^ ((x.bit_count() >> 2) & 1)
X = [x for x in range(256) if not q(x)]
assert len(X) == 136
assert [x for x in X if b(x)] == [0]+[1<<i for i in range(8)]+[255]
columns = [sum(int((x & mask) == mask) << j for j,x in enumerate(X))
           for mask in range(256) if mask.bit_count() <= 3]
assert len(columns) == 93 and rank(columns) == 84
assert rank([sum((q(x) * int((x & m)==m)) << x for x in range(256))
             for m in [0]+[1<<i for i in range(8)]]) == 9
weights = [sum(b(x)^((z ^ int(y==3))*q(x)) for x in range(256)
               for y in range(4)) for z in range(2)]
assert weights == [232,328]
print('Rank of complementary polar 2. Cubic kernel 9. Section weights', weights)
