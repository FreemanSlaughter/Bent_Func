"""Check the low-dimensional exclusion. Run with verify_period704.sh."""
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import subprocess as sp
import numpy as np
from cubictop704 import group, quotient
from check_high640 import anf, rank, wh, par


def span(v):
    b=[0]
    for x in v:b+=[x^z for z in b]
    return b


def wedge(A,r):
    out=set()
    for a in A:
        t=r&~a
        while t:
            out^={a|(t&-t)}
            t&=t-1
    return out


@cache
def restriction(d,A,t):
    # Replace the pivot bit by the sum of all other selected bits.
    R=set()
    for a in A:
        if a&t&-t:R^=wedge([a^(t&-t)],t^(t&-t))
        else:R^={a}
    if not R:return None
    return {r for r in range(1<<d) if not r&t&-t and not wedge(R,r)}


def slope_check(d,A,v,lo):
    if lo>468:return True
    tried=set()
    for basis in combinations(span(v)[1:],3):
        S=tuple(sorted(span(basis)[1:]))
        if len(set(S))!=7 or S in tried:continue
        tried.add(S)
        factors=[restriction(d,A,x)for x in S]
        if None in factors:continue
        assert all(len(q) in (1,2,8)for q in factors)
        if lo<=432 and sum(64 if len(q)==8 else 96 for q in factors)<=576:continue
        # The cubic fibre coefficient could be a nonconstant affine form.
        for a in range(1,1<<d):
            if lo>396 and a not in S:continue
            q=restriction(d,A,a)
            if q is None or all((x^a if x&a&-a else x)in q for x in S):break
        else:return True
    return False


def classify(d,A,g,cap,lo,peak):
    assert 241<lo<=cap<=680
    k=0
    v=[]
    for i in range(d,11):
        a=(g>>(i*(i-1)//2))&((1<<i)-1)
        if a>=1<<d:
            assert a==1<<(i-1) and i==d+2*k+1
            k+=1
        elif a:
            assert i==d+2*k+len(v)
            v.append(a)
    assert rank(v)==len(v)
    used=d+2*k+len(v)
    assert used in (10,11)
    if used==10:
        assert lo>241
        if lo>560:return 'moment'
    elif lo<=540:
        assert not k
    if k:
        # Pure pair in a period direction, H_B=0.
        assert peak%4==0 and 3*(256-peak//4)>cap
        return 'pair'
    if used==10:
        assert len(v)>=2
        return 'unused'
    assert len(v)>=3 and slope_check(d,A,v,lo)
    return 'triple'


def models():
    base=Path(__file__).parent
    ids=[]
    words=[]
    for name in ('boundary','high'):
        path=base/(name+'704_models.txt')
        for i,row in enumerate(path.read_text().splitlines()):
            d,*a=map(int,row.split())
            A={x for x in a if x.bit_count()==3}
            if d>8 or int(quotient(A)[1].split()[0])!=d:continue
            x=np.arange(1<<d)
            f=sum(((x&t)==t).astype(int) for t in a)%2
            w=wh(1-2*f)*(2048>>d)
            assert w[0]==640 and abs(w[1:]).max()<=384
            ids.append(name[0]+str(i))
            words.append(' '.join(map(str,[d]+sorted(A))))
    assert Counter(i[0]for i in ids)==dict(b=79,h=16)
    Path('small').write_text('\n'.join(words)+'\n')
    for i,j,*_ in group(['small']):
        if i==j:yield ids[i],words[i]


def audit(row,data):
    d,*A=map(int,row.split())
    a,m,*p=map(int,data.split())
    assert (a,m,sorted(p[:m]))==(d,len(A),A)
    n,*g=p[m:]
    assert len(g)==n*d+1 and g[-1]==0
    x=np.arange(1<<d)
    for i in range(n):
        matrix=g[d*i:d*i+d]
        assert rank(matrix)==d
        z=sum(par(x&t)<<j for j,t in enumerate(matrix))
        f=sum(((z&t)==t).astype(int)for t in A)%2
        assert [t for t in anf(f)if t.bit_count()>=3]==A
    return d,tuple(A)


def test():
    total=Counter()
    for name,row in models():
        data=sp.check_output(['./aut'],input=row+'\n',text=True)
        d,A=audit(row,data)
        source=Path(name+'.in')
        source.write_text(data)
        masks=sp.check_output(['./cover','0'],input=data,text=True,stderr=sp.DEVNULL)
        filtered=sp.run(['./filter',str(source)],input=masks,text=True,
                        capture_output=True,check=True)
        count=Counter(classify(d,A,*map(int,line.split()))for line in filtered.stdout.splitlines())
        stats=list(map(int,filtered.stderr.split()))
        assert stats[1]==len(masks.splitlines()) and stats[-1]==sum(count.values())
        print(name,*stats,*(count[z]for z in ('moment','pair','unused','triple')),flush=True)
        total.update(count)
    print('Totals',*(total[z]for z in ('moment','pair','unused','triple')))


if __name__=='__main__':
    assert __debug__
    test()
