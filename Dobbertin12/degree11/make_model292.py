# Build a model header from the output of a discovery run of check_form292.cpp.
# usage: python3 make_model292.py discovery_output weight > modelNNN.hpp
# The discovery run is the classifier compiled with -DDISCOVER and the total -DCAP292=NNN.
# Its output lists one row of monomial masks for each class found. This script copies
# the rows and the counts of light parameter sets and section scans into a header in the
# format of model292.hpp. The header is then checked by the classifier compiled without
# -DDISCOVER and by check_models292.py.
import re
import sys

out, w = sys.argv[1], int(sys.argv[2])
lines = [l.rstrip('\n') for l in open(out)]
rows = [l for l in lines if re.match(r'^ \{[0-9]', l)]
covered = [re.match(r'^Covered (\d+) parameter sets by (\d+) section scans$', l) for l in lines]
covered = [m for m in covered if m]
assert len(covered) == 1 and rows
sets, scans = int(covered[0].group(1)), int(covered[0].group(2))
n = len(rows)
for r in rows:
    entries = [int(v) for v in r.strip().rstrip(',').strip('{}').split(',')]
    assert entries[-1] == -1 and all(0 < v < 1024 for v in entries[:-1])
    assert all(bin(v).count('1') <= 3 for v in entries[:-1])
    assert len(set(entries)) == len(entries)
assert len(set(rows)) == n
width = max(len(r.strip().strip('{},').split(',')) for r in rows)
print('#pragma once')
print(f'// Representatives of the {n} ten-bit quartics of weight {w}, see form{w}.md.')
print('// The quadratic is the sum of the five adjacent pairs. Each word is the sum of all')
print('// products of two whole pairs plus the listed monomials of degree at most three.')
print('// A mask selects the variables of one monomial starting with bit zero, and -1 ends a list.')
print(f'constexpr int NCL{w}={n};')
print(f'constexpr int EXPECTED_SETS{w}={sets}, EXPECTED_SCANS{w}={scans};')
print(f'inline int q{w}(int x){{return __builtin_parity(x&(x>>1)&341);}}')
print(f'inline int B{w}(int id,int x){{')
print(f' static const int mon[{n+1}][{width}]={{')
print(' {-1},')
for r in rows:
    print(r)
print(' };')
print(' int b=(__builtin_popcount(x&(x>>1)&341)>>1)&1;')
print(' for(int i:mon[id]){if(i<0)break;b^=(x&i)==i;}')
print(' return b;')
print('}')
