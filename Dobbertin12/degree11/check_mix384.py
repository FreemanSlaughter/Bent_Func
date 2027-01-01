"""Section prices for switched 384. Requires check_label384.py."""
from check_label384 import E, S, L, walsh, np
I = np.arange(len(E))
mu, nu, rates = [], [], []
for a in range(2):
    M = L ^ a
    prices = ((1-M).sum()-walsh((1-2*(S^E))*(1-M)))//2
    rates.append(np.hstack([prices, (1-M).sum()-prices]))
    mu.append(rates[-1].min(1))
    nu.append(((3+4*M).sum()-abs(walsh((1-2*E)*(3+4*M))).max(1))//2)
for a, cap in [(6,964),(4,1116)]:
    f = 4*(a*mu[0]+(10-a)*mu[1])
    d = 3*(a*mu[0]+(10-a)*mu[1])+6*((8-a)*mu[0]+(a-2)*mu[1])
    p = a*nu[0]+(10-a)*nu[1]
    for j in I[(I!=0) & (f.min()+d.min()+p<=cap)]:
        assert np.min(f+d[I^j]+p[j])>cap
    base = f+d
    extra = []
    for l in (0,1):
        lev = (L==l)
        w = rates[l]
        s = np.sort(np.minimum(w[:,:64],w[:,64:]),axis=1)
        extra.append((144+16*l)+3*(s[:,1]-s[:,0]))
    test = I[base+4*np.minimum(*extra)<=cap]
    low = None
    for g in test:
        prices = []
        for l in (0,1):
            w = rates[l][g]
            p0 = [16-4*l,20-4*l]
            for b in range(1,64):
                for c in (0,64):
                    v = ((np.arange(64)&b).astype(np.uint8))
                    sz = (((np.bitwise_count(v)%2)^(c//64))*(L==l)).sum()
                    assert sz in p0
                    value = 224-4*int(sz)+np.min(4*w+3*w[np.arange(128)^b^c])-7*mu[l][g]
                    prices.append(value)
        value=base[g]+4*min(prices)
        low=value if low is None else min(low,value)
    print(a,cap,len(test),low)
    assert low is None or low>cap

# Restrict degree <=3 in e to the 36 labels with L=0. Exact row rank.
from itertools import combinations
basis = {}
for r in range(4):
    for coords in combinations(range(6), r):
        mask = sum(1 << i for i in coords)
        value = sum(1 << j for j in range(64) if not L[j] and (j & mask) == mask)
        while value:
            lead = value.bit_length()
            if lead not in basis:
                basis[lead] = value
                break
            value ^= basis[lead]
assert len(basis) == 35
print("Outer cubic restriction rank", len(basis))
