"""Pair bounds and 3333 geometry for the zero nine-flat proof."""
from collections import Counter
import subprocess
import sys
from check_pencil704 import MODELS,rows,rank
from check_medium656lo import sq,rk,low
from pencil672 import polars

def pair_costs():
    for r in range(5):yield 0,r,r,[0,0,32,64,92][r]
    for i in range(1,4):
        for j in range(i,5):
            for P,Q,(s,_,_) in polars(2*i,2*j):
                k=rank(rows(set(P)^set(Q)))//2
                D=sq(P)^sq(Q)
                r1,r2=rk(D,1),rk(D,2)
                w=low(2*(1+r1+r2)) if D else 0
                if i==j==3:
                    assert D or k==0
                    assert s>=4 or w>=86
                    assert s>=5 or w>=72
                    assert s>=5 or r1>=9
                    assert r1>5 or (s==6 and k<=1)
                yield i,j,k,w

def run(exe):
    models=Counter()
    for i,(d,M) in MODELS.items():
        Z=[{m>>2 for m in M if m&3==j and m.bit_count()==3} for j in [1,2]]
        Z.append(Z[0]^Z[1])
        key=''.join(map(str,sorted(rank(rows(t))//2 for t in Z)))
        models[key]+=1
        assert key[-1]>='2'
        assert (key[0]=='0')==(i in (97,98,147,148))
    records=''.join(' '.join(map(str,row))+'\n' for row in pair_costs())
    out=subprocess.check_output([exe],input=records,text=True)
    print('Residue half-ranks, classes, 3333 budgets, 2224 budgets')
    for line in out.splitlines():
        key,n,m=line.split()
        print(key,models.pop(key,0),n,m)
    assert not models

if __name__=='__main__':
    run(sys.argv[1])
