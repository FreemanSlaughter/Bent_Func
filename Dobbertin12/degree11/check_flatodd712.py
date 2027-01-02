"""Run verify_flatodd712.sh. Uniform obstruction for m>=256 and a 64-point section."""
from collections import Counter
from contextlib import redirect_stdout
from itertools import combinations
from io import StringIO
from pathlib import Path
from subprocess import run
from check_high640 import rank
from check_lowodd712 import make, readplans, tags, bits
from top_b688 import kernel


def power(A, k):
    out=set()
    for terms in combinations(A,k):
        z=0
        for t in terms:
            z |= t
        if z.bit_count()==3*k:
            out ^= {z}
    return out


def exterior_rank(D):
    return rank([sum(1<<(m|q) for q in D if not q&m) for m in (1<<x for x in range(11))])


def xor(a,v):
    out=0
    for i in bits(v):
        out ^= a[i]
    return out


def columns(top):
    # Rows are affine monomials, columns are pairs. A top contributes if
    # every index missing from it is supplied by that row and pair.
    z=[0]*12
    for i in top:
        g=i^2047
        if g.bit_count()==2:
            z[0]^=1<<g
            for j in range(11):
                if not g>>j&1:
                    z[1+j]^=1<<g
                else:
                    a=g^(1<<j)
                    for k in range(11):
                        if a!=1<<k:
                            z[1+j]^=1<<(a|(1<<k))
        else:
            assert g.bit_count()==3
            for j in bits(g):
                z[1+j]^=1<<(g^(1<<j))
    return z


def defect(A):
    W=power(A,3)
    D=power(A,2)
    top=set(W)
    for a,b,c in combinations(A+[3,5,6],3):
        if (a|b|c).bit_count()==8:
            top^={a|b|c}
    # Matrix Xi, extended to include the constant.
    rows=[0]+[sum(1<<(2047^(m|q)) for q in W if not q&m) for m in (1<<x for x in range(11))]
    r=rank(rows)
    B=kernel(rows)
    assert r in (4,6) and len(B)==12-r
    def reduce(a):
        return [xor(a,v) for v in B]
    Z=reduce(columns(top))
    vari=[]
    for s in (512,1024):
        for y in (8,16,32,64,128,256):
            m=s|y
            vari.append(reduce(columns({m|q for q in D if not q&m})))
    idx=[i for i in range(len(Z)) if any(q[i] for q in vari)]
    fixed=[v for i,v in enumerate(Z) if i not in idx]
    q=rank(fixed)
    if r==4:
        assert len(idx)==2
        if q==5:
            # No nontrivial combination of the two rows may lie in the fixed span.
            for mask in (1,2,3):
                a=[xor([v[idx[0]],v[idx[1]]],mask) for v in vari+[Z]]
                assert rank(fixed+a[:-1])<rank(fixed+a)
        else:
            assert q==6
            # The two remaining rows cannot both lie in the fixed span.
            paired=[u[idx[0]]|(u[idx[1]]<<2048) for u in vari+[Z]]
            space=fixed+[v<<2048 for v in fixed]+paired[:-1]
            assert rank(space+[paired[-1]])>rank(space)
        return r,q,r+7
    assert not idx and q==6
    return r,q,r+6


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    with redirect_stdout(StringIO()):
        make()
    counts=Counter(defect([7]+terms+[1536|j for j in tags(z)])
                   for terms in readplans() for z in range(8))
    assert counts=={(4,5,11):184,(4,6,11):928,(6,6,12):152}
    print('r, fixed rank and lower bound on h',sorted(counts.items()))
    for r,q,h in counts:
        assert 16+2*h-r>=34
    D=2*((16+7*792+12*34+31)//32)
    assert D==374
    odd=[(3312-7*D)//6,(78592-161*D)//132]
    even=[(3840-7*D-p//2)//6 for p in [768,896]]
    assert max(odd+even)<140
    print('D', D, 'odd', odd, 'even', even)
    print('top r cross nodes covered spectral')
    rows=Path(__file__).with_name('lowodd712_alltops.txt').read_text().splitlines()
    assert len(rows)==135
    count=0
    for i,line in enumerate(rows):
        d,*terms=map(int,line.split())
        A=[v for v in terms if v.bit_count()==3]
        assert d==11 and exterior_rank(power(A,2))==11
        r=exterior_rank(power(A,3))
        assert r in (4,6)
        inp=' '.join(map(str,[len(A),*A]))+'\n'
        p=run(['./flat'],input=inp,text=True,capture_output=True,check=True)
        cross,nodes,covered,left=map(int,p.stdout.split())
        assert covered==1<<44
        print(i,r,cross,nodes,covered,left,flush=True)
        count+=left
    print('total spectral checks',count)


if __name__=='__main__':
    main()
