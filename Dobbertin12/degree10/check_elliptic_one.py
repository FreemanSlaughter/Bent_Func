"""Multiplication ranks for the small-phase comparison in elliptic_one.md."""
from itertools import combinations

def rank(rows):
    pivots={}
    for row in rows:
        while row:
            i=row.bit_length()
            if i not in pivots:
                pivots[i]=row
                break
            row^=pivots[i]
    return len(pivots)

def profile(n,G):
    return [rank(sum(1 << (v|g) for g in G if not g&v)
                 for v in range(1<<n) if v.bit_count()==i)
            for i in range(n//2-1)]

if __name__=='__main__':
    for j in (3,4,5):
        C={x|y for x,y in combinations([3<<(2*i) for i in range(j)],2)}
        for digits in ('','1357','1235','1234'):
            if j==3 and digits=='1357':continue
            extra={sum(1<<(int(d)-1) for d in digits)} if digits else set()
            p=profile(2*j,C^extra)
            print(j,digits or 'none',p)
            bound=(2*sum(p[:-1])+p[-1])<<(10-2*j)
            assert bound >= {3:96,4:160,5:212}[j]
    assert profile(8,{15,240})==[1,8,12]
