"""Count extended-affine classes from three Kavut–Yücel seeds. Pure Python."""
from collections import Counter
from math import prod

seeds = [
    '68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DB'
    'B75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12',
    '125425D30A398F36508C06817BEE122E250D973314F976AED58A3EA9120DA4FE'
    '0E4D4575C42DD0426365EBA7FC5F45BE9B2F336981B5E1863618F49474F6FE00',
    '3740B6A118A1E19642A85E2B7E2F3C3CB65FA0D95EC9DB1EA92BDB3666185AE0'
    '087F5FE6E0757106A12FC918754C40E8A1BCCB7A714032A8961456E066E8A801'
]
V=range(512)

def transform(y):
    z=list(y)
    i=1
    while i<len(z):
        for j in range(len(z)):
            if j&i==0:
                z[j],z[j+i]=z[j]+z[j+i],z[j]-z[j+i]
        i*=2
    return z

def refine(a):
    labels={}
    result=[]
    for x in V:
        pairs=Counter(tuple(sorted((a[y],a[x^y]))) for y in V)
        descriptor=(a[x],tuple(sorted(pairs.items())))
        result.append(labels.setdefault(descriptor,len(labels)))
    return result

def preserving(a):
    # Ordered span S and all image lists T still preserving the colours.
    S=[0]
    T=[(0,)]
    counts=Counter(a)
    while len(S)<512:
        x=min(set(V)-set(S),key=lambda x:(counts[a[x]],x))
        U=[]
        for t in T:
            for v in V:
                if a[x]!=a[v] or v in t:
                    continue
                if all(a[x^y]==a[v^z] for y,z in zip(S,t)):
                    U.append(t+tuple(v^z for z in t))
        S=S+[x^y for y in S]
        T=U
    return len(T)

def affine(g):
    return all(g[x]==(g[0]^ (sum(g[1<<j]^g[0] for j in range(9) if x>>j&1)%2)) for x in V)

def check():
    distributions=[]
    orders=[]
    words=[]
    for i,seed in enumerate(seeds,1):
        g=[int(seed,16)>>x&1 for x in V]
        assert max(map(abs,transform(1-2*b for b in g)))==28
        assert not any(affine([g[x]^g[x^h] for x in V]) for h in range(1,512))
        a=[abs(sum(1-2*(g[x]^g[x^h]) for x in V)) for h in V]
        hist=Counter(a)
        assert hist not in distributions
        distributions.append(hist)
        for _ in range(3):
            a=refine(a)
        orders.append(preserving(a))
        words.append(g)
        print("Seed",i,"absolute autocorrelations",sorted(hist.items()),"group bound",orders[-1])
    assert orders==[6,6,12]
    n=prod(512-2**i for i in range(9))
    total=0
    for i,p in enumerate(orders):
        for j in range(i,len(orders)):
            denom=p*orders[j]*(1+(i==j))
            count=(n-(p if i==j else 0)+denom-1)//denom
            print("Seeds",i+1,j+1,"classes at least",count)
            total+=count
    assert total==25*n//288
    print("Order of GL(9,2)",n,"total lower bound",total)
    # Independently rebuild the two-layer switch reported by the search.
    changes={74,81,124,137,164,191,271,276,290,471,481,506}
    u=[words[0][x&511]^(x>=512)^((x>>9 in (0,3)) and (x&511 in changes)) for x in range(2048)]
    w=transform(1-2*b for b in u)
    assert max(map(abs,w))==56
    ac=transform(t*t for t in w)
    assert sum(x!=0 for x in ac)==768
    print('24-change example, peak',max(map(abs,w)),'nonzero autocorrelations',sum(x!=0 for x in ac))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
