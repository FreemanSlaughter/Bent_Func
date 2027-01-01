"""Integer checks for the exclusion of J with an affine factor.
Run as python3 check_nofactor.py in the degree11 directory.
"""
from itertools import combinations_with_replacement
from check_factor11 import rows,excess,possible

profiles=list(rows())
pairs=list(combinations_with_replacement(range(14),2))
tops=(0,0,16,32,46)
def rank(i):
    # Half the rank on the 8-dimensional cell direction.
    assert i>=7
    return (2,2,2,3,3,3,4)[i-7]

def breaks(i,j,w):
    # (least c, lower bounds on a_i+h_i/2 and a_j+h_j/2)
    if w>384:
        return [(0,64,64),(2,0,0)] if (i,j,w)==(9,10,448) else [(0,0,0)]
    if (i,j)==(9,10):
        return [(0,128,128),(24,128,74),(32,74,74),(40,0,0)]
    if (i,j)==(10,11):
        return [(0,96,96),(24,0,0)]
    m=(0,0,64,64,32,128,96)
    return [(0,m[i-7],m[j-7]),(24,0,0)]

def regimes(i,j,w):
    if i!=10 or j!=10:
        yield breaks(i,j,w),[(t,excess(profiles[i][0],profiles[j][0],t)) for t in (0,16,32,48)]
        return
    for s in (0,64,128,256):
        for d in ((0,64) if s==128 else (0,)):
            cuts=breaks(i,j,w)
            if w==384 and s in (64,128) and not d:
                cuts=[(0,128,128),(24,74,74),(40,0,0)]
            yield cuts,[(0,65536-64*(s+d)),(32,16384+32*s)]

def lower(i,b,A,k):
    _,h,H=profiles[i]
    v=max(A,k-h//2,-(256*(2*b-H)//(512-b))-h//2)
    if v>A:v=max(v,A+4)
    return v+v%2

def check(i,j,w):
    _,h,_=profiles[i]
    _,g,_=profiles[j]
    hints=[(48,48,0),(0,48,4*tops[rank(i)]),(48,0,4*tops[rank(j)])]
    if rank(i)==rank(j)==2:hints.append((0,0,64))
    remaining=set()
    for limits,bounds in regimes(i,j,w):
        for A,B,bmin in hints:
            for b in range(bmin,384,4):
                for c,k,l in limits:
                    a0,a1=lower(i,b,A,k),lower(j,b,B,l)
                    d0=7*(h+g)+12*(a0+a1)+16
                    d1=(7*w+12*(b+c)+63)//64*64
                    slack=min((E+t*(1020+d1//32))//8-256-d0-d1 for t,E in bounds)
                    if slack>=0:remaining.add((A,B,a0,a1,b,c,slack))
    return remaining

def main():
    survivors=[(i,j) for i,j in pairs if possible((profiles[i],profiles[j]),384)]
    assert survivors==[(7,10),(9,9),(9,10),(9,13),(10,10),(10,11),
                      (10,13),(11,11),(12,12),(12,13),(13,13)]
    answers={}
    for i,j in survivors:
        for w in (384,448,480,496,512):
            v=check(i,j,w)
            if v: answers[i,j,w]=v
    assert answers=={(9,10,384): {(48,0,48,20,128,32,16)}}
    print("Affine factor: 105 profile pairs, 11 after the initial test, one final row resolved in the proof.")
if __name__=='__main__': main()
