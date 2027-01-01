"""Weight 564 is impossible. Run with NumPy 2 and the earlier degree-11 files."""
from collections import Counter
import numpy as np

from check_r10pairs import Q, forms, gram, hr, mul, sq
from check_vary552 import model, spaces, wh, flats


def products():
    counts = Counter()
    for p in forms():
        floor = gram(tuple(sorted(mul(sq(Q), p))))
        counts[2*hr(p), 2*hr(set(p)^set(Q)), floor] += 1
    minima = [min(f for i, j, f in counts if i == d) for d in range(2, 11, 2)]
    assert sum(counts.values()) == 512 and minima == [32, 42, 42, 40, 50]
    assert {j for i, j, f in counts if i == 8 and f <= 42} == {2}
    print('Product floors', minima, 'at rank eight, complementary rank two')


def affine(k):
    v = np.arange(1 << k)
    a = 1-2*(np.bitwise_count(v[:, None] & v[None, :]).astype(int) % 2)
    return np.r_[a, -a]


SIGNS = [affine(k) for k in range(6)]


def check_signs(vals, target):
    # Each wrong sign at index i uses 2 |vals[i]| of the loss budget.
    def extend(k, signs, budget):
        if len(signs) == len(vals):
            assert budget != 0, 'quadratic sign attaining the target'
            return
        new = vals[len(signs):2*len(signs)]
        choices = SIGNS[k]*signs
        losses = abs(new).sum()+choices@new
        for i in np.flatnonzero(losses <= budget):
            extend(k+1, np.r_[signs, choices[i]], budget-losses[i])

    assert vals[0] == 0
    extend(0, np.ones(1, dtype=int), abs(vals).sum()-target)


def projections(b, d):
    F = wh(model(b))
    assert F[0] == b
    F[0] = 0
    m = 512-(512 >> (d//2))
    target = b+(1 << (d//2))*(b+m-564)
    if b == 232:
        assert target > {4: 400, 6: 1144}[d]
        check_signs(F[:1 << d], target)
        print('Weight', b, 'rank', d, 'target', target, 'one clique, no match')
        return

    k = 6 if b == 260 else 4
    H = F.reshape(-1, 1 << k)
    retained, tested = Counter(), Counter()
    for a in range(max(0, d+k-10), min(d, k)+1):
        Xs = np.array(list(spaces(k, a)))
        for Y in spaces(10-k, d-a):
            reps = [i for i in range(1 << (10-k)) if all(i ^ j > i for j in Y[1:])]
            coset = {i: row for row, i in enumerate(reps)}
            sums = abs(H[np.array(reps)[:, None] ^ np.array(Y)]).sum(axis=1)
            maxima = sums.max(axis=0)
            maxima[0] = sums[0, 0]
            caps = maxima[Xs].sum(axis=1)
            for idx in np.flatnonzero(caps >= target):
                X = Xs[idx]
                retained[a] += 1

                def walk(values, budget):
                    size = len(values)
                    if size == len(X):
                        pts = [int(x)+((int(t)^y) << k)
                               for x, t in zip(X, values) for y in Y]
                        assert len(set(pts)) == 1 << d
                        assert abs(F[pts]).sum() == target+budget
                        tested[a] += 1
                        check_signs(F[pts], target)
                        return
                    for i in reps:
                        new = i ^ values
                        loss = sum(int(maxima[x]-sums[coset[y], x])
                                   for y, x in zip(new, X[size:2*size]))
                        if loss <= budget:
                            walk(np.r_[values, new], budget-loss)

                walk(np.array([0]), int(caps[idx]-target))

    print('Weight', b, 'rank', d, 'target', target, 'projection pairs', dict(retained),
          'spaces', dict(tested), 'no match')
    assert (sum(retained.values()), sum(tested.values())) == {
        (260, 4): (85, 85), (260, 6): (232, 232),
        (264, 4): (27, 27), (264, 6): (27, 2),
        (268, 4): (20, 20), (268, 6): (102, 102),
    }[b, d]


if __name__ == '__main__':
    products()
    for weight in (232, 260, 264, 268):
        flats(weight, 564)
        for rank in (4, 6):
            projections(weight, rank)
