"""Extract the open rank-eight profiles from the new verification log."""
from collections import defaultdict
import csv
from pathlib import Path

root = Path(__file__).parent
lines = defaultdict(list)
full = set()
group = None
for row in (root / 'determinant_checks.txt').read_text().splitlines():
    if row.startswith('Weight '):
        group = row
    col = row.split()
    if group == 'Weight 1088, variation dimension one' and len(col) == 11 and col[0] in {'0', '1'}:
        offset, active, cost, h = map(int, col[:4])
        types = [s[:2] for s in col[4:]]
        f = types[0]
        j = sorted(types[1:3]) if offset else [f]
        key = offset, active, h, f, ' '.join(j), ' '.join(sorted(['03'] + types))
        lines[key].append(cost)
    if group == 'Weight 1024, variation dimension three' and len(col) == 9 and col[0] in {'1', '2'}:
        full.add((2*int(col[0]), int(col[1]), *col[2:]))
assert len(full) == 21 and sum(k[0] == 4 for k in full) == 4
assert len(lines) == 51 and sum(map(len, lines.values())) == 97
assert sum(k[0] for k in lines) == 24

def write(name, header, data):
    with (root / name).open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(header)
        out.writerows(data)

write('open1024.csv', ['residual_rank', 'polar_span'] + [f'mask_{i}' for i in range(1,8)], sorted(full))
write('open1088.csv', ['J_offset', 'active_on_F_zero', 'polar_span', 'F_type', 'J_types',
                       'sorted_types', 'detailed_rows', 'lowest_cost', 'allowance'],
      [(*key, len(v), min(v), 3264-min(v)) for key, v in sorted(lines.items())])
