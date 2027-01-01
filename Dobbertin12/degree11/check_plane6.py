"""Price lower bounds, multiplied by 56. Internal rank labels are half-ranks."""
from itertools import permutations, product
from functools import lru_cache


@lru_cache(None)
def price(k, t, free, mismatch, thin):
    # i inactive, j active cells with zero projected label.
    # If projection is affine its zero set is empty or a flat.
    value = min(28*(16-t)-(28 >> k)*i + (32,14,5)[k]*j + mismatch*(7*t-j)
                for i in range(17-t) for j in range(t+1)
                if free or i+j == 0 or (i,j) == (16-t,t)
                or i+j in (1,2,4,8) and i-j <= (2 if t == 10 else 4))
    if k == 0 and thin and t in (6,8):
        value = max(value, {6:56, 8:80}[t] + mismatch*6*t)
    return value


def rows():
    for zj,zf in product((1,0), repeat=2):
        for h in range(5-zj):
            for g in range(1,5-zf):  # F takes at least one high value
                if zj and zf and h != g:
                    continue
                if h==0 and (g==1 or (zf and g!=2)):
                    continue
                J = [0]*zj+[1]*(4-zj-h)+[2]*h
                F = [0]*zf+[1]*(4-zf-g)+[2]*g
                best = (10**7,)
                for r in range(3):   # zero, one, at least two residual polars
                    for P in product((0,1),repeat=4):
                        if not r and any(P):continue
                        if r and zj and not P[0]:continue
                        if zj and h==1 and r and not(P[1] or P[2]):continue
                        if zj and h==1 and r and P[3] and not(P[1] and P[2]):continue
                        if not zj and h==1 and r:
                            # At least two of the three low values have disjoint planes
                            # when F hits zero and the direction contains a high value.
                            if zf and not any(P[:3]):continue
                        j = sum((0,224,336)[k]+P[i]*(112 if r<=1 or k>0 else 168)//(1<<k)
                                for i,k in enumerate(J))
                        if zj and h==1 and r==2 and P[1]+P[2]==1:
                            j+=28
                        if h==0:j=max(j,896 if zj else 1008)
                        if zj and h==1:j=max(j,924)
                        thin = r<=1 or (not zj and h==1 and zf and sum(P[:3])==1)
                        Q = P if zj and zf else [int(r>0)]*4
                        for tops in ((6,10,10,10),(12,8,8,8)):
                            for a in sorted(set(permutations(tops))):
                                for K in (0,1):
                                    s = j+sum(price(k,t,p,(k==2)^K,thin)
                                              for k,t,p in zip(F,a,Q))
                                    best = min(best,(s,r,a,P,K))
                yield (zj,zf,h,g),best


if __name__=='__main__':
    for case,best in rows():
        print(case,best)
        assert best[0] > 1444
