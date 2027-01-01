"""Replay the two-period comparison on the 221 boundary and high cores."""
from census704 import models
from itertools import combinations
from collections import Counter
import subprocess
from pathlib import Path

def square(mon):
    triples=[m for m in mon if m.bit_count()==3]
    return any(u.bit_count()==6 and count%2 for u,count in
               Counter(a|b for a,b in combinations(triples,2)).items())

def spectral():
    # Split pair. h is the half rank of a nonzero mixed coefficient Q.
    for h in range(1,5):
        b=((256-(256>>h))+160-176)//2
        D=2*((1236+3*b+7)//8)
        for odd in (False,True):
            # h>=2: the cost alone suffices.
            cap=1664-7*D//2 if odd else 1920-4*D
            if cap<480:continue
            assert h==1
            # Four magnitudes, each repeated four times.
            floor=min(768-48*x+(4*(max(0,x-2)**2-1) if odd else 16*(x*x//2-x))
                      for x in range(0,13,1 if odd else 2))
            assert floor>cap
    for x in range(13):
        pen=max(0,x-2)**2-x%2
        assert 768-24*x+pen>579
        if x%2==0 and 768-24*x+4*(x*x//2-x)<=680:
            assert x in (6,8) and 768-24*x+4*(x*x//2-x)==672
    print('split pair budgets verified')

if __name__=='__main__':
    assert __debug__
    spectral()
    rows=[]
    for tag,(d,mon) in models():
        if d==9 and tag[0] in 'bh':
            assert square(mon)
            rows.append(' '.join(map(str,[tag,d]+mon)))
    assert len(rows)==221
    data=subprocess.check_output(['./rank704'],input='\n'.join(rows)+'\n',text=True)
    assert data==Path(__file__).with_name('rank704_checks.txt').read_text()
    ok=[];left=[]
    for source,row in zip(rows,data.splitlines(),strict=True):
        tag,m,k,z,rho,bound=row.split()
        assert source.split()[0]==tag
        if int(z):
            left.append(tag)
        else:
            assert int(m)>=160 and int(k)>=56 and int(rho)>=176
            ok.append(tag)
    assert len(ok)==202
    print('covered',Counter(s[0] for s in ok))
    print('remaining',*left)
