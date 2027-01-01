"""Balanced parity with one affine odd phase. Pure Python."""
from itertools import product
from check_balanced_two import valid, remaining

def rows():
    for u in [(0,3,3,3),(0,3,3,4),(0,3,4,4),(0,4,4,4)]:
        for r in product(range(5),repeat=4):
            if any(u[i]==u[i+1] and r[i]>r[i+1] for i in range(3)):continue
            if valid(u,r):
                for d in range(5):
                    s=remaining(u,r,d)
                    if s>=0:yield ''.join(map(str,u)),''.join(map(str,r)),d,s
if __name__=='__main__':
    for x in rows():print(*x)
