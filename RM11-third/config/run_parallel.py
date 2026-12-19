"""Run the same integer tests on independent models and report in catalog order."""
from concurrent.futures import ThreadPoolExecutor
import subprocess
import sys
from cut_models import DEFAULT

def run(block):
    return subprocess.run(['../build/cut_check'],input='1\n'+block,text=True,
                          stdout=subprocess.PIPE,check=True).stdout

n = int(sys.stdin.readline())
assert n == len(DEFAULT)
blocks = []
for i in DEFAULT:
    row = sys.stdin.readline()
    assert int(row.split()[0])==i
    counts = sys.stdin.readline()
    nrows = int(counts.split()[0])
    blocks.append(row+counts+''.join(sys.stdin.readline() for _ in range(nrows)))
assert not sys.stdin.read().strip()
with ThreadPoolExecutor(max_workers=4) as workers:
    results = {i:workers.submit(run,blocks[DEFAULT.index(i)])
               for i in sorted(DEFAULT,key=lambda j:j not in (2,14,15,18))}
    for i in DEFAULT:
        print(results[i].result(),end='',flush=True)
