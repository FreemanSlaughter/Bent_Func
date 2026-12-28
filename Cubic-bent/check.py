"""Run all finite checks in this directory with Python 3.10+ and g++."""
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile
sys.dont_write_bytecode = True
import example58
import verify51
import indirect12
import re

root = Path(__file__).resolve().parent

def run(*args):
    return subprocess.check_output(args, cwd=root, text=True)

def compare(name, data):
    assert (root/name).read_text().split() == data.split(), name

def check_anf(n, terms, evaluate):
    # Both sides have degree <= 3. Equality on all inputs of weight <= 3
    # determines all coefficients by triangular inversion on subsets.
    ts = set(terms)
    assert len(ts)==len(terms) and all(1<=len(t)<=3 for t in terms)
    assert all(0<=t[0]<=t[-1]<n and tuple(sorted(set(t)))==t for t in ts)
    for k in range(4):
        for t in combinations(range(n), k):
            v = sum(1<<j for j in t)
            value = sum(s in ts for j in range(k+1) for s in combinations(t,j))%2
            assert value==evaluate(v), (n,t)

def check_seed(n):
    terms=verify51.anf(n)
    d=n-6
    masks,basis=verify51.SEEDS[n]
    def p(w):
        x,u,v=w&((1<<d)-1),(w>>d)&7,w>>(d+3)
        A=masks[0]^verify51.comb(masks[1:],v)
        return verify51.dot(u,verify51.cube(3,v))^verify51.quadratic(d,A,x)
    linear=sum(p(x)<<i for i,x in enumerate(basis))
    def h(t):
        return p(verify51.comb(basis,t))^verify51.dot(linear,t)
    check_anf(n,terms,h)

def check_spectrum(n):
    terms=verify51.anf(n)
    table=[0]*(1<<n)
    for term in terms:
        table[sum(1<<i for i in term)]^=1
    for j in range(n):
        step=1<<j
        for k in range(0,len(table),2*step):
            for i in range(k,k+step):
                table[i+step]^=table[i]
    table=[1-2*x for x in table]
    for j in range(n):
        step=1<<j
        for k in range(0,len(table),2*step):
            for i in range(k,k+step):
                a,b=table[i],table[i+step]
                table[i],table[i+step]=a+b,a-b
    target=1<<(n//2)
    assert all(abs(x)==target for x in table)
    print(f'n={n}, {len(terms)} cubic terms, Walsh magnitude {target}',flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O.")
    compare("checks51.txt",run(sys.executable,"verify51.py"))
    indirect12.check()
    handout=(root/"reproduce.tex").read_text()
    columns=[tuple(map(int,line.split()[1:])) for line in handout.splitlines()
             if re.match(r"^L[12] +[0-9]",line)]
    assert tuple(columns)==example58.COLS
    print("Both 14-bit maps in the handout match the verifier.",flush=True)
    for n in verify51.SEEDS:
        check_seed(n)
    for n in range(10,23 if '--extended' in sys.argv else 19,2):
        check_spectrum(n)
    exported=run(sys.executable,"example58.py")
    assert exported.splitlines()==(root/'anf58.txt').read_text().splitlines()
    terms=[tuple(map(int,line.split())) for line in exported.splitlines()]
    assert len(terms)==527
    check_anf(58,terms,example58.f)
    print('All 527 terms checked against the 58-variable formula.',flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        for src in ('verify58','verify52','rref52'):
            exe=str(Path(tmp)/src)
            run('g++','-O3','-std=c++17',src+'.cpp','-o',exe)
            out=run(exe,*(['1','2'] if src=='rref52' else []))
            if src=='verify52':
                compare('checks52.txt',out)
                for b in range(2):
                    c=example58.butterfly([example58.phi(b,u) for u in range(16384)],False)
                    mask=sum(c[(1<<i)|(1<<j)|(1<<k)]<<r
                             for r,(i,j,k) in enumerate(combinations(range(14),3)))
                    assert f"{mask:091x}" in out
            elif src=='verify58':
                compare('checks58.txt',out)
            else:
                assert 'seed 1 rank spectrum 8:23 10:2706 12:13654 found 0' in out
                assert 'seed 2 rank spectrum 8:9 10:2440 12:13934 found 0' in out
            print(f"{src}.cpp passed.",flush=True)
    print("All checks passed.")
