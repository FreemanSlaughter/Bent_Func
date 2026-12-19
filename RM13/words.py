"""Count individual words using the projected stabilizer orders from count.py.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import prod


def ea(n):
    return (1 << (2*n + 1)) * prod((1 << n) - (1 << i) for i in range(n))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    orders = (252, 252, 42)
    assert all(ea(11) % h == 0 and ea(13) % (24*h) == 0 for h in orders)
    seeds = sum(ea(11) // h for h in orders)
    flags = 8191 * 4095 * 2
    marked = flags * seeds * seeds
    with_three = flags * seeds * (1 << 23)
    assert with_three == 3 * sum(ea(13) // (24*h) for h in orders)
    total = marked - 2 * (with_three // 3)
    print("11-variable seed words", seeds)
    print("13-variable words with one affine derivative direction", marked - with_three)
    print("13-variable words with three affine derivative directions", with_three // 3)
    print("13-variable words in the extended-affine closure", total)


if __name__ == "__main__":
    main()
