"""Two remaining checks for m > 288 at weight 688. See high680.md."""
import numpy as np

from check_nine648 import wh


def parity(x):
    return np.bitwise_count(x).astype(np.int64) & 1


def edge():
    """m = 296. Nine-bit sections, one shared unused bit removed."""
    x = np.arange(256)
    a = ((x & 7) == 0).astype(np.int64) ^ ((x & 56) == 0)
    p, q = (x >> 6) & 1, x >> 7
    u = np.r_[a, a ^ (p*q)]
    v = abs(wh(1-2*u))
    assert v[256] == 72 and v[1:].max() == 72 and u.sum() == 148
    reached = []
    for rank in range(4):
        base = a ^ parity(x & (x >> 3) & ((1 << rank)-1))
        sums = wh(1-2*base[:64])
        for h in range(64):
            y = 2*abs(int(sums[h]))
            z = 120-y
            if z % 16 or abs(y-z) > 96-72:
                continue
            reached.append((rank, h, y, z))
            d = base ^ parity(h & x) ^ int(sums[h] < 0)
            for i in range(64):
                for j in range(64):
                    paired = d ^ ((p ^ parity(x & i)) * (q ^ parity(x & j)))
                    g = wh(1-2*paired)
                    assert g[0] == y
                    f = wh(1-2*(paired ^ (p*q)))
                    for k in np.flatnonzero(abs(f) == z):
                        l = f[x ^ k] * np.sign(f[k])
                        # Swapping l and g only changes the sign of their difference.
                        if np.max(abs(l+g)[1:] + v[1:256]) <= 96:
                            assert np.max(abs(l-g) + v[256:]) > 96
    assert reached == [(0, 0, 72, 48), (1, 9, 56, 64)]
    print('m=296 paired rank, linear mask and sums', reached, 'no extension')


def coupling():
    """m = 304. Seven-bit sections, two shared unused bits removed."""
    x = np.arange(128)
    a = ((x & 7) == 0).astype(np.int64) ^ ((x & 56) == 0)
    v = wh(1-2*a)[1:]

    def build(c):
        out = []
        for i in range(512):
            base = a ^ (parity(c & x)*(x >> 6))
            for j in range(3):
                base ^= parity(x & ((i >> (3*j)) & 7))*((x >> (3+j)) & 1)
            h = wh(1-2*base)
            for k in np.flatnonzero(abs(h) == 32):
                g = h[x[1:] ^ k] * np.sign(h[k])
                if np.max(abs(v) + abs(g)) <= 40:
                    out.append((i, g))
        assert len(out) == 640
        return out

    first, second, last = map(build, (9, 18, 27))
    third = [[] for _ in range(512)]
    for k, h in last:
        third[k].append(h)
    assert all(len(row) in (0, 2) for row in third)
    valid = np.array([len(row) > 0 for row in third])
    array = np.zeros((512, 2, len(v)), dtype=np.int16)
    array[valid] = np.array([row for row in third if row])
    j = np.array([k for k, _ in second])
    y = np.array([h for _, h in second], dtype=np.int16)[:, None, :]
    v = v.astype(np.int16)
    count = 0
    for i, h in first:
        h = h.astype(np.int16)
        ok = valid[i ^ j]
        z = array[(i ^ j)[ok]]
        count += 2*len(z)
        reject1 = np.max(abs(v+h) + abs(y[ok]+z), axis=2) > 40
        reject2 = np.max(abs(v-h) + abs(y[ok]-z), axis=2) > 40
        assert (reject1 | reject2).all()
    assert count == 516096
    print('m=304 triples tested', count, 'no extension')


if __name__ == '__main__':
    assert __debug__
    edge()
    coupling()
