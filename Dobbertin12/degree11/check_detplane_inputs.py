"""Recover the 151 scalar profiles used in detplane1088.md."""
from check_mv8 import main

def key(labels):
    return "".join(str(i) + str(j) for i, j in labels)

for offset, count in enumerate((139, 12)):
    profiles = main(2, 2, 1, offset, 0)
    assert len(profiles) == count
    for price, dim, j0, f0, n, f, j, p in profiles:
        print(price, dim, j0, f0, n, key(f), key(j), key(p))
