"""Cross-check the full cubic list and reconcile phase model numbers."""
from collections import Counter
from pathlib import Path
import subprocess
import sys
import numpy as np
import pencil672
import check_small672
import check_triples672
from check_high640 import anf, wh
here = Path(__file__).resolve().parent

def high():
    for line in (here / 'class672_checks.txt').read_text().splitlines():
        mode, i, *args = line.split()
        if mode in ('boundary','net','inner') and i.isdigit() and args[0].isdigit():
            d,*terms=map(int,args)
            yield mode[0]+i,(d,terms)

def models():
    yield from check_small672.MODELS.items()
    for i,j in pencil672.MODELS.items():
        yield 'P%02d'%i,j
    for i in range(24):
        a=check_triples672.model(i)
        yield 't'+str(i),(len(a).bit_length()-1,anf(a))
    for n,pair in high():
        if n!='i0':yield n,pair

def alternate():
    for line in (here / 'aux672.txt').read_text().splitlines():
        i,d,*terms=line.split()
        yield i,(int(d),list(map(int,terms)))

def word(pair):
    d,t=pair
    x=np.arange(1<<d)
    return sum(((x&m)==m).astype(int) for m in t)%2

def check():
    def render(p):
        d,t=p
        return ' '.join(map(str,[d]+t))+'\n'
    def reduce(data):
        return subprocess.check_output([sys.argv[1]],text=True,input=data,stderr=subprocess.PIPE).splitlines()
    c=Counter()
    reps={}
    for name,p in models():
        d,t=p
        z=word(p)
        assert max(m.bit_count() for m in t)==3 and z.sum()*2048==672*len(z)
        m=(1344-max(abs(wh(1-2*z)[1:]))*(2048//len(z)))//4
        c[int(m),d]+=1
        reps[name]=render(p)
    print(sorted(c.items()))
    left=reduce(''.join(reps.values()))
    print(len(reps),len(left))
    assert len(left)==len(reps)==99
    for i,z in reps.items():
        if z.rstrip() not in left:
            print(i,'equals',[j for j,q in reps.items() if j!=i and len(reduce(q+z))==1])
    for n,p in alternate():
        targets=[j for j,q in reps.items() if j.startswith('b') and len(reduce(q+render(p)))==1]
        assert targets==[n]
        print(n,targets)
if __name__=='__main__':check()
