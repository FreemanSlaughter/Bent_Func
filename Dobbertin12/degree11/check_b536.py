"""Exact comparisons for balanced T with radical-independent J of weight 536."""
import numpy as np
import check_bal10 as earlier

def normal_form(w):
    assert w == 536
    def m(i):
        return sum((((i>>a)&mask).bit_count()+1)//2
                   for a,mask in [(0,15),(4,15),(8,3)])-2
    M=np.array([m(i) for i in range(1024)])
    B=((M+1)%4<2).astype(int)
    r=1-2*(M%2)
    d=2*M-3
    assert np.all((r*(1-4*B)-d)%8==0) and B.sum()==268
    E=((r*(1-4*B)-d)//8)%2
    assert sum(abs(earlier.wh(d)))==7168 and E.sum()==24
    return B,r,d,E

def check():
    old=earlier.definitions
    try:
        earlier.definitions=normal_form
        zero=[788480,[(1,1152),(3,1287),(6,8),(7,4604),(15,624384),
                      (17,402688),(18,549120),(23,219648),(26,951808)]]
        small=[43008,[(1,64),(3,71),(7,252),(15,34560),(19,61440),
                      (21,88576),(23,78336),(25,32),(27,16896),(29,35840)]]
        large=[43008,[(1,64),(3,71),(7,252),(15,34560),(16,52736),
                      (18,27136),(22,10240),(25,32),(27,16896)]]
        final=[5632,[(1,8),(3,9),(7,36),(15,4352),(17,2816),(18,3840),
                     (23,1536),(26,6656),(28,256)]]
        def bound(rs,cert,limit,D=None):
            data=earlier.comparison(536,rs,D)
            upper=earlier.verify(data,cert)//cert[0]
            print('weight upper bound',upper,'required below',limit)
            assert upper<limit
        bound([('V',0,0)],zero,32)
        bound([('V',64,64),('off',14,1024)],small,14)
        bound([('V',64,64),('off',16,1024)],small,12)
        bound([('V',96,1024)],large,12)
        for g,a in [(0,0),(17592422514688,1008),(17592186044479,783),(17592186044416,1792)]:
            D,S=earlier.decode(536,g,a)
            print('polar',g,'affine',a,'D weight',D.sum(),'parity weight',S.sum())
            bound([('V',0,0)],final,int(S.sum()),D)
    finally:
        earlier.definitions=old

if __name__=='__main__':
    check()
