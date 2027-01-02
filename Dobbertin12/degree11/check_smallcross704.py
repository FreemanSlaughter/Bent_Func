"""Exact checks for smallcross704.md. Uses only core Python."""
from fractions import Fraction
from itertools import product
from check_twovol704 import defect


def walsh(k,l,internal):
    # Triple x0 x1 x2, k completed y pairs and l mixed partners.
    assert l<=min(3,6-2*k)
    masks=[7]
    masks.extend(3<<(3+2*i) for i in range(k))
    masks.extend((1<<i)+(1<<(3+2*k+i)) for i in range(l))
    masks.extend(m for i,m in enumerate([3,5,6]) if internal>>i&1)
    s=[(-1)**sum(x&m==m for m in masks) for x in range(512)]
    for a in range(9):
        b=1<<a
        for x in range(512):
            if not x&b:
                s[x],s[x+b]=s[x]+s[x+b],s[x]-s[x+b]
    assert all(y%16==0 and y//16%2==(k==3) for y in s)
    return Fraction(sum(map(abs,s)),512)


def cmax(d):
    return (1920-4*d)//3


def main():
    assert min(k+l for k in range(4) for l in range(4) if 2*k+l==7)>=4
    assert 1+7*960//16>408 and cmax(410)<96
    assert 16*(8+16)-32<370 and cmax(370)==146
    assert 146-128<32 and cmax(392)<120
    assert defect(568,0)==390 and defect(576,0)>390
    costs=[256,128,192,224,240]
    assert min(costs[i]+costs[j] for i,j in product(range(5),repeat=2) if i+j>=4)==352
    assert 352+256>568
    print('quadratic levels: c<=146, D>=370, wt J+wt K<=568 if c>=120')
    for k,expected in enumerate([[Fraction(5,2),3,4,8],[5,6,8,16],[10,12,16],[20]]):
        values=[]
        for l,r in enumerate(expected):
            assert {walsh(k,l,j) for j in range(8)}=={r}
            values.append(str(r))
        print('pure half-rank',k,'ratios',*values)
    d=defect(256,288)
    assert d==382 and cmax(d)==130
    assert 16*(8+20)-32<d+3*64//4
    assert 16*(12+16)-32<d+3*96//4
    c=(1664-7*d//2)//3
    assert c==109 and (c-64)//2<24 and c-64-2*16<32
    a=min(i for i in range(0,1025,8) if (1024-2*i-384)*384<=512*32)
    d=defect(256,a)
    assert a==304 and d==388 and cmax(d)==122
    assert (122-64)//2<32 and 122-64-2*16<32
    print('rank eight: wt K>=',a,'D>=',d,'c<=',cmax(d))


if __name__=='__main__':
    assert __debug__
    main()
