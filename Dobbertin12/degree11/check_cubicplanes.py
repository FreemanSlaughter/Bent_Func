"""The two plane tests at weight 256 in the cubic phase. No numerical solver."""
import itertools
from collections import defaultdict

def split8():
    # Evaluate all squarefree monomials through degree four. On the complement
    # of B, the only kernel generator must be B itself.
    low=[i for i in range(256) if i.bit_count()<=4]
    pts=[i for i in range(256) if i.bit_count() in (3,4,5,6)]
    outside=sum(1<<i for i in pts)
    B=outside^((1<<256)-1)
    piv={}
    for x in low:
        v=sum(1<<i for i in range(256) if i&x==x)
        while v&outside:
            i=(v&outside).bit_length()-1
            if i not in piv:
                piv[i]=v
                break
            v^=piv[i]
        else:
            assert v==B
    assert len(piv)==len(low)-1
    def reduce(v):
        for i in sorted(piv,reverse=True):
            if v>>i&1:
                v^=piv[i]
        return v
    vals=[reduce(1<<i)&outside for i in pts]
    # No nonempty support of size at most four has zero syndrome.
    synd={0}
    for i,v in enumerate(vals):
        assert v not in synd
        synd.add(v)
        for u in vals[:i]:
            assert u^v not in synd
            synd.add(u^v)
    print('Eight-bit split rank',len(piv),'distinct syndromes',len(synd))

def split10():
    # Reuse the three proven cases of split10.md, extending only the final
    # test to record every pair of weights in the same total range.
    from pathlib import Path
    from contextlib import redirect_stdout
    from io import StringIO
    src=Path(__file__).with_name("check_split10.py").read_text()
    i=src.index('    assert not (128 <= a')
    j=src.index('\n',i)
    src=src[:i]+'    if a+c<=296: pairs.add(tuple(sorted((a,c))))'+src[j:]
    result=set()
    with redirect_stdout(StringIO()):
        exec(compile(src,'check_split10.py','exec'),{'pairs':result})
    assert result=={(0,232),(64,212),(64,228),(64,232)}
    print('Ten-bit split pairs',sorted(result))

def possible(v):
    return v%4==0 and (v in (0,64) or v>=96)

def ten(a,c):
    if not possible(a) or not possible(c):
        return False
    a,c=sorted((a,c))
    if not a:
        return c in (232,260,264) or c>=268
    return a+c>=300 or (a==64 and c in (212,224,228,232))

def eight(a,c):
    if not possible(a) or not possible(c):
        return False
    a,c=sorted((a,c))
    if not a:
        return c in (184,216) or c>=224
    return a+c>=224

def planes():
    kept=[]
    for c in range(112,489,4):
        upper=488-c
        def rows(test):
            return [(a,u) for u in range(0,c//2+1,4)
                    if possible(u) and possible(c-u)
                    if not (u==64 and c==128)
                    for a in range(0,upper+1,4) if possible(a)
                    if test(a,u) and test(a,c-u)]
        A,D=rows(ten),rows(eight)
        if not A or not D:
            continue
        a0,d0=min(A)[0],min(D)[0]
        slack=4*upper-4*a0-3*d0
        if slack<0:
            continue
        kept.append(c)
        print('c',c,'maximum b',upper,'a,d minima',a0,d0,'slack',slack)
        if c in (112,116):
            assert 2*a0-upper>84
            assert all(a==232 and u==0 for a,u in A if a<=a0+slack)
        if c in (368,424,464):
            assert all(d==0 for d,u in D if d<=d0+slack)
        if c==368:
            assert all(u==184 for d,u in D if d==0)
    assert kept==[112,116,368,424,464]

if __name__=='__main__':
    split8()
    split10()
    planes()
