"""Partition all 160 b24 allowances and check the list of 20 remaining classes.

Run beside the proof scripts. This checks coverage and produces no phase bounds itself.
"""
import ast
from collections import Counter
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
assert __debug__


def direct_table():
    tree = ast.parse((root / "check_b24_joint672.py").read_text())
    func, = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "direct"]
    table, = [n for n in func.body if isinstance(n, ast.Assign) and n.targets[0].id == "table"]
    return ast.literal_eval(table.value)


def partition():
    direct = direct_table()
    lines = (root / "b24_masks672.txt").read_text().splitlines()
    assert len(lines) == 51
    totals = Counter()
    rows = ['index\tmask\tb_cap\te_cap\tproof\tadditional_check']
    for i, line in enumerate(lines):
        mask, *pairs = line.split()
        assert pairs and len(set(pairs)) == len(pairs)
        for pair in pairs:
            b, e = map(int, pair.split(':'))
            proofs = []
            if (b, e) == (33, 672):
                proofs.append("coupled-high")
            if i in (6, 21, 22, 26, 27) and e > 611:
                proofs.append("coupled-mixed")
            if i in (14, 15, 23, 24, 44, 49, 50) and e <= 644:
                proofs.append("edge")
            if i in (26, 27) and (b,e) == (49,582):
                proofs.append("pair")
            if i in (45, 46, 47, 48):
                proofs.append("central")
            if i in direct and e <= direct[i][1]:
                proofs.append("joint")
            assert proofs and (len(proofs) == 1 or proofs == ['edge','joint']), (i, pair)
            totals[proofs[0]] += 1
            rows.append(f'{i}\t{mask}\t{b}\t{e}\t{proofs[0]}\t{proofs[1] if len(proofs)>1 else "-"}')
    assert totals == {"coupled-high":20, "coupled-mixed":12, "edge":45,
                      "pair":2, "central":14, "joint":67}, totals
    assert sum(totals.values()) == 160
    print("b24, disjoint counts", dict(totals))
    return '\n'.join(rows)+'\n'


def classes():
    pencils = {row.split()[0]: tuple(map(int,row.split()[1:3]))
               for row in (root/'pencil672_checks.txt').read_text().splitlines()
               if row.startswith('P') and row[1:3].isdigit()}
    a = [3,7,15,27,28,31,32]
    b = [2,4,5,6,8,24,25,29,30]
    counts = Counter()
    names = set()
    for length, indices in [(10,a),(11,b)]:
        for i in indices:
            name = f'P{i:02}'
            m, d = pencils[name]
            assert d == length and name not in names
            names.add(name)
            counts[m] += 1
    assert counts == {192:12,224:4}
    for i in (21,22,23,24):
        name = 'b'+str(i)
        assert any(row.startswith('boundary '+str(i)+' 10 ') for row in
                   (root/'class672_checks.txt').read_text().splitlines())
        names.add(name)
        counts[256] += 1
    assert len(names) == 20
    print('Classes by minimum section weight', dict(counts))


if __name__ == '__main__':
    target = root/'coverage_b24_672.tsv'
    classes()
    rows = partition()
    if sys.argv[1:] == ['--write']:
        target.write_text(rows)
    else:
        assert target.read_text() == rows
