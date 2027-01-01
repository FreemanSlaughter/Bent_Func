"""Generator for the linear programs behind r10pairs.md and r10lp.md.

python3 r10lp_gen.py regress   rebuild the LP of check_r10pairs.py from its own row function, solve it,
                               extract exact integer certificates, pass them through the archive's
                               verifier, and compare with the published table.  About 20 seconds.
python3 r10lp_gen.py table     solve the strengthened LP of r10lp.md for all 63 entries, branch on the
                               four quadratic weights where that helps, and write r10lp.json.
python3 r10lp_gen.py survey    float optima of every weight branch (no certificates), for the record.
python3 r10lp_gen.py ablate    float optima when the new row families are added one at a time.
python3 r10lp_gen.py floor66   float optima of the root program when the sextic floor 66 is raised (hypothetical).
python3 r10lp_gen.py branches  certificates that close weight branches (empty, or bound below 580); writes
                               r10lp_branches.json.  About four minutes.

Needs numpy, scipy, and highspy (pip install highspy scipy).  The verifiers need none of them.
The solver is only a search tool.  Every certificate is re-derived in exact rational arithmetic from
the optimal basis and is then checked by the standalone verifiers.
"""
from fractions import Fraction
from itertools import product, permutations
from math import lcm, floor
from pathlib import Path
import json
import sys
import time

import numpy as np
import highspy
from scipy.sparse import csc_matrix

import check_r10pairs as old
import r10lp_check as new

HERE = Path(__file__).parent


# ---------------------------------------------------------------------------------------------
# LP tools: maximize c.x subject to A x <= b, x >= 0.

def solve(c, A, b):
    m, n = A.shape
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('solver', 'simplex')
    h.setOptionValue('primal_feasibility_tolerance', 1e-9)
    h.setOptionValue('dual_feasibility_tolerance', 1e-9)
    inf = highspy.kHighsInf
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = n, m
    lp.col_cost_ = np.array(c, dtype=np.double)
    lp.col_lower_ = np.zeros(n)
    lp.col_upper_ = np.full(n, inf)
    lp.row_lower_ = np.full(m, -inf)
    lp.row_upper_ = np.array(b, dtype=np.double)
    lp.sense_ = highspy.ObjSense.kMaximize
    S = csc_matrix(A.astype(np.double))
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = S.indptr
    lp.a_matrix_.index_ = S.indices
    lp.a_matrix_.value_ = S.data
    h.passModel(lp)
    h.run()
    name = h.modelStatusToString(h.getModelStatus())
    if name != 'Optimal':
        return name, None, None, None, None
    sol, bas = h.getSolution(), h.getBasis()
    colb = [k for k, s in enumerate(bas.col_status) if s == highspy.HighsBasisStatus.kBasic]
    rown = [k for k, s in enumerate(bas.row_status) if s != highspy.HighsBasisStatus.kBasic]
    return name, h.getInfo().objective_function_value, np.array(sol.row_dual), colb, rown


def fsolve(M, rhs):
    n = len(M)
    aug = [[Fraction(int(v)) for v in r] + [Fraction(int(s))] for r, s in zip(M, rhs)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [v / p for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [a - f * bb for a, bb in zip(aug[r], aug[col])]
    return [aug[r][n] for r in range(n)]


def dual_ok(c, A, mult):
    tot = np.zeros(A.shape[1], dtype=object)
    den = 1
    for v in mult.values():
        den = lcm(den, v.denominator)
    for r, v in mult.items():
        tot = tot + int(v * den) * A[r].astype(object)
    return all(int(tot[s]) >= den * int(c[s]) for s in range(A.shape[1])), den


def exact_dual(c, A, b, y, colb, rown, slack_rows=()):
    """Exact nonnegative multipliers.  First try the optimal basis.  If that fails, round the float
    duals and repair the pointwise inequality with the rows in slack_rows (whose coefficients are 1 on
    a set of columns that together cover every column)."""
    if colb is not None and len(colb) == len(rown):
        M = [[int(A[r, s]) for r in rown] for s in colb]
        sol = fsolve(M, [int(c[s]) for s in colb])
        if sol is not None and all(v >= 0 for v in sol):
            mult = {r: v for r, v in zip(rown, sol) if v != 0}
            ok, den = dual_ok(c, A, mult)
            if ok:
                return mult, 'basis'
    mult = {r: Fraction(float(v)).limit_denominator(10 ** 6) for r, v in enumerate(y) if v > 1e-9}
    tot = np.zeros(A.shape[1], dtype=object)
    for r, v in mult.items():
        tot = tot + v * A[r].astype(object)
    for r in slack_rows:
        cols = [s for s in range(A.shape[1]) if A[r, s] == 1]
        gap = max([Fraction(int(c[s])) - tot[s] for s in cols] + [Fraction(0)])
        if gap > 0:
            mult[r] = mult.get(r, Fraction(0)) + gap
            tot = tot + gap * A[r].astype(object)
    ok, den = dual_ok(c, A, mult)
    assert ok
    return mult, 'rounded'


def certify(c, A, b, slack_rows=()):
    """Return ('Optimal', float value, exact bound, scale, integer multipliers, method)
    or ('Infeasible', None, None, 0, integer multipliers, method)."""
    name, val, y, colb, rown = solve(c, A, b)
    if name == 'Optimal':
        mult, how = exact_dual(c, A, b, y, colb, rown, slack_rows)
        den = 1
        for v in mult.values():
            den = lcm(den, v.denominator)
        im = {r: int(v * den) for r, v in mult.items()}
        bound = Fraction(sum(k * int(b[r]) for r, k in im.items()), den)
        return name, val, bound, den, im, how
    assert name == 'Infeasible', name
    # Farkas certificate from the elastic problem: minimize theta with A x - theta <= b.
    m, n = A.shape
    A2 = np.concatenate([A, -np.ones((m, 1), dtype=np.int64)], axis=1)
    c2 = np.zeros(n + 1, dtype=np.int64)
    c2[n] = -1
    name2, val2, y2, colb2, rown2 = solve(c2, A2, b)
    assert name2 == 'Optimal' and val2 < -1e-7, (name2, val2)
    M = [[int(A2[r, s]) for r in rown2] for s in colb2]
    sol = fsolve(M, [int(c2[s]) for s in colb2])
    assert sol is not None and all(v >= 0 for v in sol)
    mult = {r: v for r, v in zip(rown2, sol) if v != 0}
    ok, den = dual_ok(np.zeros(n, dtype=np.int64), A, mult)
    assert ok
    im = {r: int(v * den) for r, v in mult.items()}
    assert sum(k * int(b[r]) for r, k in im.items()) < 0
    return 'Infeasible', None, None, 0, im, 'farkas'


# ---------------------------------------------------------------------------------------------
# Task 1: regression against the published table.

def old_tags():
    tags = ['origin', 'Parseval1-', 'Parseval-1-', '0n+', '1n+', '0q+']
    for p in (0, 1):
        tags += [(p, 'weight lo', z) for z in (1, 2, 3)]
        for h in range(1, 8):
            for bq, bm in product((0, 1), repeat=2):
                for z in range(4):
                    for flip in (0, 1):
                        for flipmask in ((0, 1) if z else (0,)):
                            tags.append((p, 'weight', h, bq, bm, z, flip, flipmask))
        for kind in ('occ', 'F'):
            tags += [(p, kind, s, z, sign) for s in (1, -1) for z in range(4) for sign in (1, -1)]
    return tags


def regress():
    table = old.floors()
    tags = old_tags()
    published = json.loads((HERE / 'r10pairs.json').read_text())
    t0 = time.time()
    same = 0
    print('i j   (new certificate through check_r10pairs.check, published value, LP optimum) for t=992,1024,1056')
    for (i, j), bounds in sorted(table.items()):
        line = []
        for t in (992, 1024, 1056):
            e = int(t == 1024)
            S = list(old.states(e))
            A = np.zeros((len(tags), len(S)), dtype=np.int64)
            b = np.zeros(len(tags), dtype=np.int64)
            for r, tag in enumerate(tags):
                for k, st in enumerate(S):
                    A[r, k], b[r] = old.inequality(tag, st, 496 if e else t // 2, i, j, bounds)
            c = np.array([st[0] * (st[4] + st[5]) for st in S], dtype=np.int64)
            name, val, bound, den, im, how = certify(c, A, b)
            cert = [den, {tags[r] if isinstance(tags[r], str) else repr(tags[r]): k for r, k in im.items()}]
            mine = old.check(t, i, j, bounds, cert)
            pub = old.check(t, i, j, bounds, published[f'{i}{j}-{t}'])
            if name == 'Optimal':
                assert mine == 4 * (bound // 4) and abs(float(bound) - val) < 1e-6
            else:
                assert mine is None
            assert mine == pub, (i, j, t, mine, pub)
            same += 1
            line.append((mine, pub, None if val is None else round(val, 3)))
        print(i, j, *line, flush=True)
    print('all', same, 'entries of the published table reproduced with new exact certificates')
    print('time', round(time.time() - t0, 1), 's')


# ---------------------------------------------------------------------------------------------
# Task 2: the strengthened LP.

class Cell:
    def __init__(self, t, i, j, bounds):
        self.t, self.i, self.j, self.bounds = t, i, j, bounds
        self.e = int(t == 1024)
        self.nq = 496 if self.e else t // 2
        self.S = list(old.states(self.e))
        self.tags = new.all_tags(bounds)
        ctx = self.ctx({})
        self.A = np.array([[new.row(tag, st, ctx)[0] for st in self.S] for tag in self.tags], dtype=np.int64)
        self.c = np.array([st[0] * (st[4] + st[5]) for st in self.S], dtype=np.int64)
        self.slack = [self.tags.index(('n', 0, 1)), self.tags.index(('n', 1, 1))]

    def ctx(self, fix):
        return (self.nq, self.i, self.j, self.bounds, fix)

    def rhs(self, fix):
        ctx = self.ctx(fix)
        return np.array([new.row(tag, self.S[0], ctx)[1] for tag in self.tags], dtype=np.int64)

    def value(self, fix):
        name, val, y, colb, rown = solve(self.c, self.A, self.rhs(fix))
        return val

    def leaf(self, fix):
        b = self.rhs(fix)
        name, val, bound, den, im, how = certify(self.c, self.A, b, self.slack)
        return {'fix': dict(fix), 'scale': den, 'mult': {repr(self.tags[r]): k for r, k in sorted(im.items())}}, bound, val

    def allowed(self, key):
        return new.allowed(self.i if key[0] == 'm' else self.j)

    def tree(self, order, target, budget):
        """Leaves proving w <= target (a multiple of four) by branching in the given order."""
        leaves = []

        def go(fix, depth):
            if len(leaves) > budget:
                return
            leaf, bound, val = self.leaf(fix)
            if bound is None or 4 * (bound // 4) <= target or depth == len(order):
                leaves.append((leaf, bound))
                return
            for v in self.allowed(order[depth]):
                go({**fix, order[depth]: v}, depth + 1)

        go({}, 0)
        return leaves


def survey_cell(cell):
    vals = {}
    for full in product(*[cell.allowed(k) for k in new.KEYS]):
        vals[full] = cell.value(dict(zip(new.KEYS, full)))
    return vals


def make_table(do_tree=True):
    fl = new.floors()
    cert = {}
    t0 = time.time()
    print('i j t   hull LP optimum, certified hull bound, best branch optimum, final bound, leaves')
    for (i, j), bounds in sorted(fl.items()):
        for t in (992, 1024, 1056):
            cell = Cell(t, i, j, bounds)
            root, bound, val = cell.leaf({})
            leaves = [(root, bound)]
            hull = None if bound is None else 4 * (bound // 4)
            best = None
            if bound is not None:
                assert abs(float(bound) - val) < 1e-5, (bound, val)
            if do_tree and bound is not None:
                vals = [v for v in survey_cell(cell).values() if v is not None]
                best = max(vals) if vals else None
                target = -4 if best is None else 4 * floor((best + 1e-6) / 4)
                if target < hull:
                    trees = []
                    for order in permutations(new.KEYS):
                        tr = cell.tree(order, target, min([len(x) for x in trees] + [200]))
                        trees.append(tr)
                    leaves = min(trees, key=len)
            final = [4 * (b // 4) for _, b in leaves if b is not None]
            final = max(final) if final else None
            cert[f'{i}{j}-{t}'] = [l for l, _ in leaves]
            print(i, j, t, None if val is None else round(val, 3), hull, None if best is None else round(best, 3),
                  final, len(leaves), flush=True)
    (HERE / 'r10lp.json').write_text(json.dumps(cert, separators=(',', ':')))
    print('wrote r10lp.json,', (HERE / 'r10lp.json').stat().st_size, 'bytes, time', round(time.time() - t0, 1), 's')


def survey():
    fl = new.floors()
    for (i, j), bounds in sorted(fl.items()):
        for t in (992, 1024, 1056):
            cell = Cell(t, i, j, bounds)
            hull = cell.value({})
            vals = survey_cell(cell)
            live = {k: v for k, v in vals.items() if v is not None}
            top = sorted(live.items(), key=lambda kv: -kv[1])[:3]
            print(i, j, t, 'hull', None if hull is None else round(hull, 2), 'feasible branches', len(live), 'of', len(vals),
                  'top', [(k, round(v, 2)) for k, v in top], flush=True)


def ablate():
    """LP optima (float) for nested row families.
    A: the rows of check_r10pairs.py with its floors.      B: A with both Parseval sums as equalities.
    C: B with exact counts and exact wt q on both sides.   D: C with upper bounds on wt m and wt(q+m).
    E: D with the cell floors (the root LP of r10lp.md).   F: best weight branch."""
    fo, fn = old.floors(), new.floors()

    def keep(tag, level):
        kind = tag[0]
        if kind == 'P':
            return tag[2] == -1 or level >= 1
        if kind == 'n':
            return tag[2] == 1 or level >= 2
        if kind == 'q':
            return level >= 2 or tag[2] == -1 or tag[1] == 0
        if kind in 'mk':
            return tag[2] == -1 or level >= 3
        if kind == 'w':
            return tag[6] < 4
        return True

    print('i j t      A        B        C        D        E        F')
    for (i, j) in sorted(fn):
        if i + j > 8:
            continue
        for t in (992, 1024, 1056):
            cell = Cell(t, i, j, fn[i, j])
            b = cell.rhs({})
            nq = cell.nq
            vals = []
            for level in range(4):
                rows = [r for r, tag in enumerate(cell.tags) if keep(tag, level)]
                bb = b[rows].copy()
                for k, r in enumerate(rows):
                    tag = cell.tags[r]
                    if tag[0] == 'w':
                        bb[k] = -fo[i, j][tag[2], tag[6]]
                    if tag[0] == 'q' and tag[2] == -1 and level < 2:
                        bb[k] = -496
                live = [k for k, r in enumerate(rows) if not (cell.tags[r][0] == 'w' and bb[k] == 0)]
                vals.append(solve(cell.c, cell.A[[rows[k] for k in live]], bb[live])[1])
            vals.append(cell.value({}))
            br = [v for v in survey_cell(cell).values() if v is not None]
            vals.append(max(br) if br else None)
            print(i, j, t, *[('%8.3f' % v) if v is not None else '   None ' for v in vals], flush=True)


def branches():
    """For every live entry, a list of closed nodes.  A node fixes some of the four weights, in the order
    m0, k0, m1, k1.  It is closed when its program is infeasible or its exact bound is below 580."""
    fl = new.floors()
    out = {}
    t0 = time.time()
    for (i, j), bounds in sorted(fl.items()):
        if i + j > 8:
            continue
        for t in (992, 1024, 1056):
            cell = Cell(t, i, j, bounds)
            closed = []
            nopen = 0

            def go(fix, depth):
                nonlocal nopen
                val = cell.value(fix)
                if val is None or val < 580 - 1e-4:
                    leaf, bound, _ = cell.leaf(fix)
                    if bound is None or bound < 580:
                        closed.append(leaf)
                        return
                if depth == 4:
                    nopen += 1
                    return
                key = new.KEYS[depth]
                for v in cell.allowed(key):
                    go({**fix, key: v}, depth + 1)

            go({}, 0)
            out[f'{i}{j}-{t}'] = closed
            print(i, j, t, 'closed nodes', len(closed), 'open branches', nopen, flush=True)
    (HERE / 'r10lp_branches.json').write_text(json.dumps(out, separators=(',', ':')))
    print('wrote r10lp_branches.json,', (HERE / 'r10lp_branches.json').stat().st_size, 'bytes, time', round(time.time() - t0, 1), 's')


def floor66():
    """Sensitivity to the floor for sextics with top Gamma_3 of a rank-ten form.  The raised values are
    hypothetical: r10lp_sharp.py shows that 66 is attained.  Floating point, orientation only."""
    fn = new.floors()
    print('i j    floor: optima at t=992, 1024, 1056')
    for (i, j) in sorted(fn):
        if i + j > 8 or 5 not in (i, j):
            continue
        for val in (66, 72, 80, 90):
            d = dict(fn[i, j])
            keys = [(1, 1)] + ([(7, 3)] if j == 5 else []) + ([(2, 2)] if i == 5 else [])
            assert all(d[k] == 66 for k in keys)
            for k in keys:
                d[k] = val
            for h in range(1, 8):
                d[h, 0] = max(d[h, 0], 2 * max(d[h, k] for k in (1, 2, 3)))
            vals = [Cell(t, i, j, d).value({}) for t in (992, 1024, 1056)]
            print(i, j, '  %2d:' % val, *[('%7.2f' % v) if v is not None else ' infeasible' for v in vals], flush=True)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'regress':
        regress()
    elif mode == 'table':
        make_table()
    elif mode == 'hull':
        make_table(False)
    elif mode == 'survey':
        survey()
    elif mode == 'ablate':
        ablate()
    elif mode == 'floor66':
        floor66()
    elif mode == 'branches':
        branches()
    else:
        print(__doc__)
