"""Exact arithmetic checks for cross704.md."""
from check_twovol704 import cap, defect


def main():
    assert 32*370 > 8192+512*4+8*165
    print("minimum N wt(K) D cap(c) cap(c) if divided square vanishes")
    for mu,expected in ((128,(320,394,137,114)),
                        (112,(312,390,142,120)),
                        (96,(304,388,144,122))):
        n=512-2*mu
        a=min(i for i in range(0,1025,8) if (1024-2*i-n)*n<=32768)
        d=defect(a,256)
        values=(a,d,cap(d)//3,max(1920-4*d,1664-7*d//2)//3)
        print(mu,n,*values)
        assert values==expected
    assert 128+2*8>137 and (142-112)//2<16 and (122-96)//2<16
    for mu,d in [(112,390),(96,388)]:
        margin=d+3*mu//4+32-16*8
        assert margin>0 and margin**2>16**2*512
        print("minimum",mu,"squared comparison",margin**2,">",16**2*512)


if __name__=="__main__":
    assert __debug__
    main()
