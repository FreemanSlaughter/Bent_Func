"""Three dual bounds for the affine rank-eight cells at weight 1088."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as choices, product
from collections import Counter

def walsh(sig):
    if len(sig)==1:return sig
    a,b=walsh(sig[::2]),walsh(sig[1::2])
    return [x+y for x,y in zip(a,b)]+[x-y for x,y in zip(a,b)]

def transform(S,v):
    d=dict(zip(S,v))
    return tuple(abs(x) for x in walsh([d.get(i,0) for i in range(16)]))

def q(i):return (i & (i>>1) & 5).bit_count()%2

dom={
    6:[i for i in range(16) if q(i)],
    10:[i for i in range(16) if not q(i)],
    8:[i for i in range(16) if ((i&3)==3) ^ bool(i&4)],
    12:[i for i in range(16) if (i&3)!=3],
}
assert len({tuple((i&x).bit_count()%2^s for x in dom[6])
            for s in range(2) for i in range(16)})==32
assert all(sum((i&x).bit_count() for x in dom[6])%2==0 for i in range(16))

def row(s,odd=False):
    for sig in product((1,-1),repeat=s):
        if not odd or sig.count(-1)%2:yield transform(dom[s],sig)

def bound(n1,n2,s,t,p,r,den):
    for a in choices(range(len(p)),n1):
        for b in choices(range(len(r)),n2):
            v=[2*i for i in a+b]
            cost=sum(p[i] for i in a)+sum(r[i] for i in b)
            for _ in range(2):
                v[0]*=-1
                assert den*sum(transform(dom[6],v))<=16*cost
    x=max(sum(p[i//2] for i in a) for a in row(s))
    y=max(sum(r[i//2] for i in b) for b in row(t))
    value=Q(n1*x+n2*y,16*den)
    print('Size',n1*s+n2*t,'row costs',x,y,'bound',value)
    return value

b52=bound(2,4,6,10,[-248,0,894,2884],[1129,1341,2235,4261,6645,9029],1192)
b60=bound(3,3,12,8,[-62,0,246,838,1494,2514,3358],[418,492,738,1318,1974],328)
assert b52+9<Q(255,16)
assert b60+Q(17,2)<Q(255,16)

assert max(map(sum,row(6,True)))==24
assert max(map(sum,row(10,True)))==40
assert max(map(sum,row(6)))==36
assert max(sum(transform([2,3,4,5,6,7],v)) for v in product((1,-1),repeat=6))==32
assert max(sum(transform([0,1,2,4],v)) for v in product((1,-1),repeat=4))==24

# The six rows on ten points have one common magnitude pattern, up to shifts.
# Nonzero magnitudes are 4 and 8. Cached column maxima for either sign parity.
tab={}
for m in choices([0,4,8],6):
    tab[m]=max(sum(transform(dom[6],(m[0]*s,)+m[1:])) for s in (1,-1))
def shifts(a):
    return {tuple(a[i^s] for i in range(16)) for s in range(16)}
patterns={min(shifts(a)) for a in row(10,True)}
assert all(set(a)<={0,4,8} for a in patterns)
best=0
for a in patterns:
    vectors=sorted(shifts(a))
    for pick in choices(vectors,5):
        total=sum(tab[tuple(sorted(col))] for col in zip(a,*pick))
        best=max(best,total)
print('Common phase patterns',len(patterns),'maximum bound',Q(best,256))
assert Q(best,256)+Q(67,8)<Q(31,2)
