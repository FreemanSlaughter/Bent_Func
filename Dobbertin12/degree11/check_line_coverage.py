"""Match the rebuilt ordered rows with the published projections and proof cases."""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

with Path(__file__).with_name('open1088.csv').open() as f:
    profiles = list(csv.reader(f))[1:]
rows = defaultdict(list)
classes = defaultdict(set)
detailed = Counter()
for line in sys.stdin:
    e, n, price, h, *raw = line.split()
    assert len(raw) == 7
    masks = [r.split('.')[0] for r in raw]
    w, p = masks[:2]
    key = (e, n, h, w, ' '.join(sorted(masks[1:3])) if int(e) else w,
           ' '.join(sorted(['03']+masks)))
    rows[key].append(int(price))
    cases = {
        'line03one': e=='0' and w=='03' and h=='1',
        'line03': e=='0' and w=='03' and h=='2' and p in ('12','21'),
        'line03tail': e=='0' and w=='03' and h=='2' and p in ('13','22'),
        'line21': w=='21',
        'line30': e=='0' and w=='30' and h in ('1','2'),
        'linerad1088': (e=='0' and w=='30' and h=='3') or (e=='1' and w in ('03','30')),
    }
    (tag,) = [tag for tag, valid in cases.items() if valid]
    classes[key].add(tag)
    detailed[e,w,tag] += 1

assert len(rows) == len(profiles) == 51
projected = Counter()
for index, (key, costs) in enumerate(sorted(rows.items())):
    assert profiles[index] == [*key,str(len(costs)),str(min(costs)),str(3264-min(costs))]
    (tag,) = classes[key]
    projected[key[0],key[3],tag] += 1
expected = {
    ('0','03','line03one'):(3,9), ('0','03','line03'):(9,33),
    ('0','03','line03tail'):(3,3), ('0','21','line21'):(1,1),
    ('0','30','line30'):(8,17), ('0','30','linerad1088'):(3,7),
    ('1','03','linerad1088'):(1,1), ('1','21','line21'):(6,7),
    ('1','30','linerad1088'):(17,19),
}
assert {k:(v,detailed[k]) for k,v in projected.items()} == expected
print('offset W proof profiles ordered')
for key, counts in expected.items():
    print(*key,*counts)
assert sum(detailed.values()) == 97
print('51 projections, 97 ordered rows, each assigned once')
