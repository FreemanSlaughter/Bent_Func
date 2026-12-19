"""Generate an exact finite model for the Stănică–Maitra conjecture at n=14.

Python 3.10+. Run without arguments to self-test, or use
    python3 rotation14.py --smt2 search.smt2
for an SMT-LIB problem. No external Python dependencies are needed.

An input is a 14-bit mask. Variable aK selects every cyclic translate of the
degree-four monomial with support K. The decimal integer K is the smallest
mask in its orbit. Reproduce the truth table of any solver witness with
    python3 rotation14.py --check K1 K2 K3 ...
where the list gives precisely the true aK. The check uses a full Walsh
transform. This generator makes no claim to have solved the instance.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from random import Random

N = 14
ALL = (1 << N) - 1


def orbit(x):
    return {(x >> i) | ((x << (N-i)) & ALL) for i in range(N)}


def submasks(x):
    y = x
    while True:
        yield y
        if not y:
            return
        y = (y - 1) & x


def parity(t):
    return 1 if t.bit_count() % 2 == 0 else -1


def cyclic_orbits():
    labels = {}
    for i in range(1 << N):
        if i not in labels:
            labels.update(dict.fromkeys(orbit(i), i))
    return labels, sorted(set(labels.values()))


LABEL, REPS = cyclic_orbits()
SEEDS = [k for k in REPS if k.bit_count() == 4]
SHORT = [k for k in SEEDS if len(orbit(k)) == 7]
ROWS = [k for k in REPS if k.bit_count() >= 10]


def xor_forms():
    """f(1_T) is the parity of the selected monomials included in T."""
    forms = {}
    for t in REPS:
        included = set()
        bits = [1 << i for i in range(N) if t & (1 << i)]
        for support in combinations(bits, 4):
            included ^= {LABEL[sum(support)]}
        forms[t] = tuple(sorted(included))
    return forms


def congruences():
    """Integral multilinear coefficients of f, grouped by rotation.

    For nonempty S this coefficient equals -1/2 times the coefficient
    of the same monomial in the integer polynomial for (-1)^f.
    """
    for s in ROWS:
        width = s.bit_count() - 7
        target = 64 if s == ALL else 0
        coef = Counter()
        for t in submasks(s):
            coef[LABEL[t]] += parity(s ^ t)
        terms = {k: v % (1 << width) for k, v in coef.items() if v % (1 << width)}
        yield s, width, target, terms


def combine(op, xs):
    """Use balanced trees with binary operators for SMT-LIB portability."""
    while len(xs) > 1:
        level = [f'({op} {x} {y})' for x, y in zip(xs[::2], xs[1::2])]
        if len(xs) % 2:
            level.append(xs[-1])
        xs = level
    return xs[0]


def emit(path, forms, eqs):
    with open(path, 'w', encoding='ascii') as fp:
        def write(x):
            print(x, file=fp)

        write('(set-logic QF_BV)')
        write('(set-option :produce-models true)')
        for k in SEEDS:
            write(f'(declare-fun a{k} () Bool)')
        # Cusick and Sanger, arXiv:1708.09313, Theorem 3.8.
        write('(assert ' + combine('xor', [f'a{k}' for k in SHORT]) + ')')
        for t, keys in forms.items():
            if keys:
                expr = combine('xor', [f'a{k}' for k in keys])
                write(f'(define-fun b{t} () Bool {expr})')
        for s, w, target, coef in eqs:
            xs = [f'(ite b{t} (_ bv{v} {w}) (_ bv0 {w}))'
                  for t, v in coef.items() if forms[t]]
            write(f'; Support {s} of size {s.bit_count()}')
            write(f'(assert (= {combine("bvadd", xs)} (_ bv{target} {w})))')
        write('(check-sat)')
        write('; If sat, uncomment the following line to extract orbit coefficients.')
        write('; (get-value (' + ' '.join(f'a{k}' for k in SEEDS) + '))')
        write('(exit)')


def walsh(f):
    w = [1-2*b for b in f]
    for i in range(N):
        u = 1 << i
        for x in range(1 << N):
            if not x & u:
                a, b = w[x], w[x | u]
                w[x], w[x | u] = a + b, a - b
    return w


def evaluate(selected):
    """Direct evaluation via the Boolean subset transform."""
    f = [0] * (1 << N)
    for k in selected:
        for j in orbit(k):
            f[j] = 1
    for i in range(N):
        u = 1 << i
        for x in range(1 << N):
            if x & u:
                f[x] ^= f[x ^ u]
    return f


def test(forms, eqs):
    assert (len(REPS), len(SEEDS), len(SHORT), len(ROWS)) == (1182, 73, 3, 108)
    counts = Counter(s.bit_count() for s in ROWS)
    assert [counts[d] for d in range(10, 15)] == [73, 26, 7, 1, 1]
    rng = Random(14373)
    samples = [[], [SEEDS[0]], SHORT, SEEDS]
    samples.extend([[k for k in SEEDS if rng.randrange(2)] for _ in range(5)])
    # A control of lower degree. The antipodal quadratic is rotation symmetric
    # and bent, so it must satisfy all congruences with the positive result.
    for selected in samples + [[129]]:
        f = evaluate(selected)
        if selected != [129]:
            chosen = set(selected)
            assert all(f[t] == len(chosen.intersection(keys)) % 2
                       for t, keys in forms.items())
        spectrum = walsh(f)
        good = True
        for s, width, target, coef in eqs:
            h = sum(f[t] * v for t, v in coef.items())
            # The signed sum over frequencies containing S is 2^(14-|S|)
            # times its integer coefficient in (-1)^f.
            actual = sum(parity(s) * spectrum[s | t] for t in submasks(ALL ^ s))
            assert (actual + (h << (15 - s.bit_count()))) % 256 == 0
            good &= (h - target) % (1 << width) == 0
        assert good == all(abs(v) == 128 for v in spectrum)
        assert good == (selected == [129])
    print('Rotation orbits of inputs:', len(REPS))
    print('Quartic orbit bits:', len(SEEDS), 'including short orbits', SHORT)
    print('Modular conditions by support size:', dict(sorted(counts.items())))
    print('Checks passed for nine quartic coefficient settings and a bent quadratic control.')


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--smt2', help='Write an SMT-LIB file with the exact conditions.')
    p.add_argument('--check', type=int, nargs='+', help='Check the selected orbit labels.')
    args = p.parse_args()
    if args.check is not None:
        if not set(args.check) <= set(SEEDS):
            p.error('Use canonical degree-four orbit representatives.')
        w = walsh(evaluate(set(args.check)))
        print('Absolute Walsh spectrum:', dict(sorted(Counter(map(abs, w)).items())))
        if not all(abs(v) == 128 for v in w):
            raise SystemExit('The function is not bent.')
        print('Verified a homogeneous rotation symmetric quartic bent function.')
        return
    forms = xor_forms()
    eqs = list(congruences())
    test(forms, eqs)
    if args.smt2:
        emit(args.smt2, forms, eqs)
        print('Wrote', args.smt2)


if __name__ == '__main__':
    main()
