"""Verify the embedded RM(1,11) witness with Python 3.10+ (standard library)."""
from collections import Counter
from pathlib import Path

HEX = (
    "4cdd540eedcf68330e1a98db5f327ba5f9f3d0f554c2980fd70ec286a4b79f69"
    "5432bd3f347da4c3686f77c23262e799af98eba4bb68a85532a40e68c2985401"
    "32bb7016b7f32a4d8ca4b0e7f526ed1b6f3f0eaf1c468ad17d4ae0682c7bf987"
    "c452dbcfc2eba235c89fdd923898bd635f58d794776454a932a40e68c2985401"
    "3258ddcf2c46ed4d5fa4db921c7b2a1bc8520e94f5f3f9d1c49fd768b7268a87"
    "7d3fb016c264bd356f4a70e77798a2638cbbe0af38eb54a932a40e68c2985401"
    "cd6788c05b3d84cc505b423dab48975a97cdf15ba03060f0ab90149712cd6796"
    "280c67f13d97183c06f1ab2444675b66f1223d0acd82abaab3e52f79cb9d57fe"
)

def transform(data):
    """Unnormalized Walsh transform of a vector of length 2048."""
    w = list(data)
    for j in range(11):
        for i in range(2048):
            k = i ^ (1 << j)
            if i < k:
                w[i], w[k] = w[i] + w[k], w[i] - w[k]
    return w

def check():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    assert len(HEX) == 512
    disk = Path(__file__).with_name("word1000.hex")
    if disk.exists():
        assert disk.read_text().strip() == HEX
    f = int(HEX, 16)  # Position x from the right, starting at zero, gives f(x).
    assert f.bit_count() == 1032
    # Form the linear span of the constant and eleven coordinate truth tables.
    affine = [0, (1 << 2048) - 1]
    for j in range(11):
        coord = sum(1 << x for x in range(2048) if (x >> j) & 1)
        affine += [g ^ coord for g in affine]
    assert len(affine) == len(set(affine)) == 4096
    distances = Counter((f ^ g).bit_count() for g in affine)
    assert distances == {1000: 1792, 1016: 256, 1032: 256, 1048: 1792}
    print("Distance, count", sorted(distances.items()))
    print("Minimum distance to RM(1,11)", min(distances))
    w = transform(1 - 2 * ((f >> x) & 1) for x in range(2048))
    assert sum(a*a for a in w) == 2048**2
    assert Counter(w) == {-48: 882, -16: 106, 16: 150, 48: 910}
    print("Walsh value, count", sorted(Counter(w).items()))
    marks = transform(int(abs(a) == 16) for a in w)
    assert marks[0] == 256
    cuts = Counter((256 + sign*t)//2 for t in marks[1:] for sign in (1, -1))
    assert sum(cuts.values()) == 4094 and min(cuts) == 48
    print("Marks in each affine ten-flat, count", sorted(cuts.items()))

if __name__ == "__main__":
    check()
