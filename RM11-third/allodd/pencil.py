"""Check the integer counts and finite alternatives in pencil.md."""

weights = {512}
for i in range(6):
    weights.update((512 - (1 << (9-i)), 512 + (1 << (9-i))))
valid = []
for m in range(0, 209, 2):
    q = (768 - m) - (576 - m//2)
    p = 576 - m//2 - q
    c = 1024 - p - 4*q
    assert (p, q, c) == (384, 192-m//2, 2*m-128)
    if min(p,q,c) < 0 or p+c not in weights:
        continue
    if m == 64:
        assert c == 0
        assert 16*((-3-1)//4+(1-1)//4) != -12
        assert all(8*b != p+c for b in (0, 32, 64))
        continue
    if m == 192:
        remaining = 256-48-m
        assert remaining//4 == 4 and remaining//4 < 8
        continue
    valid.append(m)
assert valid == [96,112,120,128,136,144,160]
print("Possible complementary marks after the rank-six tests", valid)
for n in range(11):
    assert 32*(12+2*n)//16 - (9-1) == 16+4*n < 8**2
zero_fibres = {0} | {2**j for j in range(2,7)}
sharper = [m for m in valid if 256 + 2*m in {8*(64-g) for g in zero_fibres}]
assert sharper == [96,112,128]
print("When all sections over the hyperplane are nonsingular", sharper)
