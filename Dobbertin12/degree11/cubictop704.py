"""Group models by cubic part, with verified 11-dimensional linear witnesses.

Run after compiling cubictop704.cpp as ./cubictop. Supply one or more model
files (one essential dimension and ANF mask list per line). Output i j c0 ... c10
means that substituting the map with columns c0,...,c10 into word i gives
word j modulo degree two. The first occurrence represents the orbit.
"""
import sys
import subprocess
from pathlib import Path
import numpy as np

from check_high640 import anf, rank


def images(cols):
    a=[0]
    for col in cols:
        a+=[x^col for x in a]
    return np.array(a)


def inverse(cols):
    a=images(cols)
    assert len(set(a))==len(a)
    return np.argsort(a)[1<<np.arange(len(cols))]


def quotient(t):
    """Primal basis ending in a basis of the radical of the third derivative."""
    P={}
    core=[]
    kernel=[]
    for k in range(11):
        a=1<<k
        v=sum(1<<(m^a)for m in t if m&a)
        while v:
            j=v.bit_length()
            if j not in P:
                P[j]=v,a
                core.append(1<<k)
                break
            u,b=P[j]
            v^=u
            a^=b
        else:
            kernel.append(a)
    s=len(core)
    packed=[sum(1<<j for j,x in enumerate(core)if x&m)for m in t if not m&~sum(core)]
    return core+kernel, ' '.join(map(str,[s]+packed))


def group(paths, program='./cubictop'):
    models=[]
    bases=[]
    lines=[]
    for path in paths:
        for row in Path(path).read_text().splitlines():
            d,*a=map(int,row.split())
            assert d<=11 and all(0<=x<1<<d and x.bit_count()<=3 for x in a)
            t={x for x in a if x.bit_count()==3}
            models.append(t)
            B,short=quotient(t)
            bases.append(B)
            lines.append(short)
    result=subprocess.check_output([program],input='\n'.join(lines)+'\n',text=True)
    assert len(result.splitlines())==len(models)
    axes=[1<<k for k in range(11)]
    for n,row in enumerate(result.splitlines()):
        i,j,*cols=map(int,row.split())
        assert i==n and 0<=j<=i
        middle=images(cols+axes[len(cols):])
        C=images(bases[i])[middle[inverse(bases[j])]]
        assert rank(list(map(int,C)))==11
        a=images(C)
        f=sum(((a&m)==m).astype(int)for m in models[i])%2
        assert {x for x in anf(f)if x.bit_count()==3}==models[j]
        yield i,j,*map(int,C)


if __name__=='__main__':
    assert __debug__ and len(sys.argv)>1
    for row in group(sys.argv[1:]):print(*row)
