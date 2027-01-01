"""Balanced quadratic parity, exactly two large odd polars. Pure Python."""
from itertools import combinations_with_replacement,product
from check_balanced_one import valid

# Rows correspond to zero, volume, rank-six divided square, rank-eight
# divided square, and other. Columns are half-ranks zero through four.
odd=[
    [0,0,24,66,69],
    [24,24,0,48,60],
    [48,48,36,8,42],
    [69,69,60,42,20],
    [36,36,24,24,24]]
even=[
    [0,0,0,6,15],
    [24,0,0,0,0],
    [48,18,0,0,0],
    [69,18,0,0,0],
    [36,0,0,0,0]]

def remaining(u,r,d):
    # All costs in ninths of a unit until the last division.
    room=sum([144,288,576,1152,1272][j] for j in u)
    room-=9*(33+sum([0,56,84,98,105][j] for j in r))
    cost=9*sum(even[d][j] for j in r)
    cost+=sum((9+(j==4))*odd[d][j] for j in u)
    if d==1:cost+=9*16*max(0,u.count(2)-1)
    return (room-cost)//9

def scan():
    for u in [(2,2,3,3),(2,2,3,4),(2,2,4,4)]:
        for r in product(range(5),repeat=4):
            if any(u[i]==u[i+1] and r[i]>r[i+1] for i in range(3)):continue
            if valid(u,r):
                for d in range(5):
                    s=remaining(u,r,d)
                    if s>=0:yield ''.join(map(str,u)),''.join(map(str,r)),d,s

def signs():
    def signed(r,m):
        def hat(a,f):
            return sum(val*(-1)**((a&x).bit_count()) for x,val in enumerate(f))
        out=[]
        for a in range(64):
            h=hat(a,r)
            assert abs(h)==8
            out.append(h//8*hat(a,[val*int(x in m) for x,val in enumerate(r)]))
        return out
    r=[(-1)**(x.bit_count()//2) for x in range(64)]
    m={0,1,2,4,8,16,32,63}
    assert set(signed(r,m))=={-6,2}
    r=[(-1)**((x&(x>>1)&21).bit_count()) for x in range(64)]
    h={x for x in range(64) if x%4==0 and r[x]<0}
    assert h=={12,28,44,48,52,56}
    assert set(signed(r,(h-{48})|{49,50,51}))=={-6,2}
    print('Signed maxima 2 and 2')

if __name__=='__main__':
    signs()
    left=list(scan())
    assert len(left)==29, len(left)
    for u,r,d,s in left:
        assert d in (0,1,4)
        print(u,r,['zero','volume','square6','square8','other'][d],s)
