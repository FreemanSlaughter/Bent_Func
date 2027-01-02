"""Arithmetic audit for even720.md and one_even720.md. No orbit search."""
assert __debug__, "Run without -O to enable the arithmetic checks."

def cap(d):
    return (3584-7*d)//6


for k in range(3):
    d = (324,352,376)[k]
    for e in range(2):
        def loss(x):
            return (max(0,x-2)**2 - x%2) if e else (2*x*x-4*x)
        m = min(768-24*2**k*x+4**k*loss(x) for x in range(0,33,2-e))
        assert m > (1664-7*d//2 if e else 1920-4*d)
        print("Pair",k,e,"minimum",m)


for s in range(180,231,4):
    mu = 132 if s==180 else 128
    b0 = 4 if s==180 else 0
    def floor(b):
        return 4*((4+7*s+3*max(b,b0)+15)//16)
    assert floor(0) >= 320
    assert floor(0)>=324 or s==180
    assert floor(0)>=332 or s<=184
    assert cap(floor(0))<=224
    rhs=17368-70*s
    assert 28*112+9*256 > rhs
    assert 22*b0+27*128+9*(2*mu-128) >= rhs
    assert rhs==4768 if s==180 else rhs<=4488
    for q,d in [(128,348),(256,396)]:
        assert floor((q+mu-s)//2)>=d
    if s>=184:
        for q,d in [(128,352),(192,376),(224,388)]:
            assert floor((q+mu-s)//2)>=d
    assert floor(224-s)>=352
    assert floor(3*(96+mu-s)//2)>=332
    print("Weight",4*s,"D minimum",floor(b0),"c cap",cap(floor(0)))


assert 9216+4*224<32*320
assert 8704+8*cap(328)<32*328
assert 8704+8*208==32*324
assert 9216+8*cap(352)<32*352
assert 9216+8*cap(336)-4*64<32*336
assert 9216+8*197-4*64<32*332
print("All scalar comparisons verified")


assert 256**2+511*16**2 < 512**2
assert 256**2+127*32**2 < 512**2
assert 512*4096 < (128+4*316+3*32)**2
for w in range(720, 1105, 16):
    def minimum(b):
        return 4*((16+7*w+12*b+63)//64)

    assert minimum(0) >= 316 and cap(minimum(0)) <= 228
    assert 18*128+9*280 > 17368-35*w//2
    assert 22*(256+280-w//2)//2+28*32+9*280 > 17368-35*w//2
    assert 17368-22*w < 28*55
    assert minimum(16) >= 328
    assert minimum(224-w//4) >= 352
    assert minimum((192+280-w//2)//2) >= 360
    assert minimum((224+288-w//2)//2) >= 376

assert 8704+4*cap(316) < 32*316
assert 9216+4*cap(328) < 32*328
assert 9216+8*cap(360) < 32*360
assert 10240+4*cap(360) < 32*360
assert cap(376) < 144+16
assert max(1920-4*376,1664-7*376//2) < 3*144
print("One-period scalar comparisons verified")
