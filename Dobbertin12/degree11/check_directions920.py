"""Exact arithmetic for directions920.md and the rank table in progress920.md."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def pair_max(cap):
    return max((a*a + (a+8)**2)//2 for a in range(-cap,cap-7,4))


assert [pair_max(x) for x in (8,16,10,18)] == [32,160,52,212]
assert max(36+F(160*62,1920),16+F(240*62,1920),32+F(128*62,512)) < 48
print('c=98, hypothetical upper and lower bounds on the common mean')
for k,g in enumerate([30,18,30,62],2):
    if k>=3:
        assert g == max(6*j+2*(2**(k-j)-1) for j in range(k+1))
    n = 2048-2048//4**k
    H = 18 if k<=3 else 66
    B = 52+F(160*g,512)
    U = 36+F(288*g,n)
    f = (98-U)/(162-B)
    upper = U+64*f
    lower = F(2048*98-98**2-(2047-n)*H**2,n)
    assert 0 < f < 1 and upper == 98-(98-B)*f and upper < lower
    print('k',k,'g',g,'N',n,'H',H,upper,'<',lower)

for k,D,d,a,u,v in [
    (2,384,112,[-126,6,2,-2,-4,-240,1,-4,96],F(4,5),49),
    (3,400,5152,[-5544,124,88,-116,-176,-1024,1,-32,4224],40,25),
]:
    R = 2**k
    budget = (-2048-D)*d-2048*(a[0]+a[1])-16384*a[3]-R*R*a[5]-98*a[8]
    def cost(r,s):
        return -(a[0]+a[2]*r*r+a[4]*r+a[5]*abs(s)+128*a[6]*s+4*a[7]*s*r+a[8]*(r in (-3,5)))
    assert min(cost(r,s) for r,s in product(range(-7,10,4),range(-1,2))) >= 0
    unit = min(cost(1,s) for s in range(-1,2))
    for t,j in product(range(-127,129,4),range(-1,2)):
        delta = -2*d*abs(j)-a[1]+128*a[2]*abs(j)-a[3]*t*t+4*a[4]*t*j+R*(a[6]*t+a[7]*j)
        assert delta >= max(0,u*(t*t-v)), (t,j,delta)
    need = u*(4096-64*v)
    print('k',k,'budget',budget,'unit',unit,'required',need)
    assert budget < min(8*unit,need)

print('c=100 with no empty nine-flat')
for size in (1024,2048):
    base = 3*size+4*(2048-size)
    assert base+24*157+624 < 12800
    for k,g in enumerate([30,18,30,62],2):
        cap = 2048//4**k-1+g
        allowed = [n for n in range(cap+1) if base+672+32*n+12*(cap-n)>=12800]
        if allowed:
            print('k',k,'size',size,'minimum fives',min(allowed))
            assert k==2 and size==1024 and min(allowed)==154
assert 25+124*5-3*5 > 512
assert 1920-7*400//2-768//4-300==28

# Rank-two plane. Minimum and next admissible quotient weights.
assert (4096+4*1056-512)//4 == 1952 < 128+4*392+300
assert F(56*968,24**2)<95
assert 16+F(128*94,512)<48 and 24+F(2*94,8)<48

def projection(a,b):
    return 4*sum(i*j for i,j in zip(a,b))-sum(a)*sum(b)


costs = [10**6]*4
r = [-1,1,1,1]
for g in product(range(5),repeat=4):
    y = [sign*(4*i-1) for sign,i in zip(r,g)]
    c = sum(i%2 for i in g)
    e = sum(i*(4-i) for i in g)
    loss4 = -14*projection(r,r)+2*projection(y,y)-12*projection(y,r)+4*(284*e-780*c)
    n = c-g[0]%2
    assert loss4%4==0
    costs[n] = min(costs[n],loss4//4)
print('Minimum negative-product fibre costs:',costs)
assert costs==[0,64,112,144]
assert 12*(41216-84*408-65*104)==2208 < min(28*(256-408//2)+48*24,24*104)

# Uniform bounds by spectral type. Values before individual endpoint tests.
print("k, odd D,w, even D,w")
for k,(a,b,r) in enumerate([(7,6,3132),(7,6,3192),(7,6,3312),
                             (161,132,78592),(16379,13332,7978752),(168,139,81664)]):
    B = 2*k+2 if k else 0
    Dodd = 4*((r-b*(78 if not k else 102))//(4*a))
    if k in (2,3):
        assert Dodd>=(380 if k==2 else 396)
    if k<=1:
        Deven = 404
    else:
        p = 1024-1024//2**k
        Deven = max(D for D in range(0,480,4)
                    if 3*(100 if D<400 else 104)<=1920-7*D//2-p//4)
    def weight(D):
        return 8*((16*D-16-12*B)//56)
    print(k,Dodd,weight(Dodd) if k else (weight(Dodd)-8)//16*16+8,Deven,weight(Deven) if k else weight(Deven)//16*16)
