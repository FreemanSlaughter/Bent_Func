"""Walsh correlation test for the invariant quartic obstruction in 11 variables.
Uses a polynomial basis with alpha = X mod X^11 + X^2 + 1.
"""
def powers():
    v=1
    result=[]
    for j in range(2047):
        result.append(v)
        v <<= 1
        if v & 2048:
            v ^= 2053
    # Verifies that every nonzero polynomial is a power of alpha.
    assert v==1 and sorted(result)==list(range(1,2048))
    return result

def check():
    E=powers()
    sign = [1-2*(x&1) for x in E]  # Sign of the constant coefficient.
    for order in (89,23):
        L=2047//order
        periods=[sum(sign[j::L]) for j in range(L)]
        if order==89:
            assert sorted(periods)==[-23]+[-7]*11+[9]*11
        print('Order',order,'periods and multiplicities',[(p,periods.count(p)) for p in sorted(set(periods))])
    assert set(periods)=={-9,-1,7}
    assert sorted(periods.count(a) for a in [-9,-1,7])==[11,22,56]
    indices={k for k in range(23,2047,23) if k.bit_count()<=4}
    assert indices=={(j<<i)%2047 for i in range(11) for j in (23,69)}
    # Store signs as one bit per orbit, so a product is XOR.
    def mask(e,j):
        if j < 0: # coefficient zero
            return 0
        return sum((E[(e*i+j)%2047]&1)<<i for i in range(89))
    A=[mask(23,j) for j in range(-1,23)]
    B=[mask(69,j) for j in range(-1,2047)]
    # Each nonzero frequency orbit has transform -1 + sum_i period_{a+i} beta_i.
    # beta(0)=-1.  The initial -1 cancels the sum of periods with all beta_i=-1.
    M=[]
    for a in range(89):
        M.append(tuple(sum((periods[(i+a)%89]==p)<<i for i in range(89)) for p in (-9,7)))
    assert len(set(A))==24 and len(set(B))==2048
    worst=-10**9
    for u in A:
        for v in B:
            # beta_i = +1 if the two extracted bits differ.
            z=u^v
            weight=z.bit_count()
            base=2*weight-89
            dc=-1+23*base
            L1=sum(abs(16*((z&r).bit_count()-(z&l).bit_count())-2*weight) for l,r in M)
            excess=dc+23*L1-8*dc-84992
            worst=max(worst,excess)
    print('Quartics tested',len(A)*len(B),'largest excess',worst)
    assert worst==-2944

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    check()
