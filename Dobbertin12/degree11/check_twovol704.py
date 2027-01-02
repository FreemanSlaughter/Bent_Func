"""Check scalar inequalities for the uniform two-section argument."""
from itertools import product


def defect(a, b, w=704):
    return 2*((8+2*w+3*(a+b)+15)//16)


def cap(d):
    return max(1920-4*d,1792-7*d//2)


def main():
    for a,b in [(256,256),(288,256),(288,288)]:
        d=defect(a,b)
        print('weights',a,b,'minimum D',d,'maximum c',cap(d)//3)
    d=defect(256,256)
    weights=[64,96,*range(112,166)]
    assert [(i,j) for i,j in product(weights,repeat=2)
            if i<=j and 3*(i+j)<=cap(d)]==[(64,64),(64,96)]
    assert 32*d>8192+512*4+4*96+8*64
    costs=[min(384,512>>s)for s in range(5)]
    assert max(costs[i]+costs[j]for i,j in product(range(5),repeat=2)if i+j>=3)==448
    assert (1024-448)//2==288 and cap(defect(288,256))<3*160
    d=defect(288,288)
    assert cap(d)<3*(128+2*8)
    assert max(1920-4*d,1664-7*d//2)<3*128
    print('P=0 cap',1920-4*d,'P>=1024 cap',1664-7*d//2)


if __name__=='__main__':
    assert __debug__
    main()
