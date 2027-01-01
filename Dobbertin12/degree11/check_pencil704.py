"""Affine classification of the zero nine-flat cubics. See pencil704.md."""
from collections import Counter
from itertools import product
from pathlib import Path
import subprocess
import sys
import numpy as np
from check_high640 import anf
from check_pencil656lo import rows, rank, span, sections, q9
from check_planes448 import wh
from pencil672 import polars

MODELS = {i:(int(t[0]),list(map(int,t[1:])))
          for i,t in enumerate(line.split() for line in
              Path(__file__).with_name('pencil704_models.txt').read_text().splitlines())}

def polar_options():
    hr={256:[0,2,4,6,8]}
    for i in range(2,5):
        hr[256-(256>>i)]=hr[256+(256>>i)]=[2*i]
    for a,b,c in product(sorted(hr),repeat=3):
        if not a<=b<=c or a+b+c!=704:continue
        for p,q,r in product(hr[a],hr[b],hr[c]):
            if b==c and q>r or max(p,q,r)*2>p+q+r:continue
            yield (a,b,c),(p,q,r)

X=np.arange(512)
def quadratic(A):
    return q9(A) if A else np.zeros(512,int)

def shifts(A,d):
    I=span(rows(A))
    for a in range(1<<d):
        if min(a^i for i in I)==a:
            yield np.bitwise_count(a&X).astype(int)%2

def slopes(A,target,d):
    v=quadratic(A)
    for shift in shifts(A,d):
        y=v^shift
        if y.sum()==512-target:y^=1
        if y.sum()==target:
            yield y
            if target!=256:return

def label_pairs(Q,R,b,c,d):
    """Inside slopes modulo the respective polar images, then all outside cases."""
    ys=list(slopes(Q,b,d))
    zs=list(slopes(R,c,d))
    yield from product(ys,zs)
    if d==9 or 256 not in (b,c):return
    v=X>>d&1
    if c==256:
        for y in ys:yield y,quadratic(R)^v
    if b==256:
        h=quadratic(Q)^v
        for z in zs:yield h,z
        assert c==256
        for shift in shifts(R,d):yield h,quadratic(R)^v^shift
        if d<=7:yield h,quadratic(R)^(X>>(d+1)&1)

def candidates():
    # Put the zero second polar last to preserve the first 147 model numbers.
    for (a,b,c),(p,q,r) in sorted(polar_options(),key=lambda t:t[1][1]==0):
        if not q:assert (p,r)==(4,4)
        for P,Q,(s,_,_) in (polars(p,q) if q else [([3,12],[],(0,0,0))]):
            d=p+q-s
            R=set(P)^set(Q)
            if rank(rows(R))!=r:continue
            x,=slopes(P,a,d)
            for y,z in label_pairs(Q,R,b,c,d):
                f=np.array([np.zeros(512,int),x,y,z]).T.ravel()
                assert f.sum()==704
                yield f

def small():
    for t,k,h in [(0,3,[2]),(1,0,[2,14,11,7]),(1,1,[2,14]),(1,2,[2]),(2,1,[2])]:
        polar=[2+(3<<(4+2*i)) for i in range(t)]
        mixed=[2+v+(1<<(4+2*t+i)) for i,v in enumerate([1,4,8][:k])]
        yield 4+2*t+k,[13]+polar+mixed+h

def value(d,M):
    x=np.arange(2048)
    f=sum(((x&t)==t).astype(int) for t in M)%2
    assert f.sum()==704 and not any(f[::4]) and max(t.bit_count() for t in M)==3
    assert rank(list(map(int,np.flatnonzero(wh(1-2*f[:1<<d])))))==d
    return f

def classify(exe):
    records=[]
    mins=Counter()
    for d,M in small():
        assert min(sections(value(d,M)))==128
        records.append([d,*M])
    for f in candidates():
        m=int(min(sections(f)))
        mins[m]+=1
        if m==128:continue
        assert m in (192,224)
        M=anf(f)
        d=max(M).bit_length()
        assert np.array_equal(value(d,M),f)
        records.append([d,*M])
    print('Ordered rank and weight triples',len(list(polar_options())))
    print('Records from the three labels by actual minimum',sorted(mins.items()),flush=True)
    lines=''.join(' '.join(map(str,v))+'\n' for v in records)
    result=subprocess.run([exe],input=lines,text=True,capture_output=True,check=True)
    assert result.stdout==Path(__file__).with_name('pencil704_models.txt').read_text()
    counts=Counter((int(min(sections(value(d,M)))),d) for d,M in MODELS.values())
    print('Signed Walsh test',result.stderr.strip())
    print('Minimum, essential coordinates, classes')
    for (m,d),n in sorted(counts.items()):print(m,d,n)
    assert len(MODELS)==149

if __name__=='__main__':
    classify(sys.argv[1])
