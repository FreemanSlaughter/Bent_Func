"""Exact checks for the uniform spectral inequalities in upper712.md."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from operator import xor
from functools import reduce
from math import lcm

if not __debug__:
    raise RuntimeError("Assertions required")

# Coefficients of the odd comparison. Columns 0 and 1 are constants
# for the two sides. Column 8 is positive and multiplies the cost c.
def odd(k):
    r = 2**k
    if k<=2:
        a = [-F(9,8),F(3,56),F(1,56),-F(1,56),-F(1,28),
             -F(60,7*r),F(1,28*r),-F(1,7*r),F(6,7)]
    elif k==3:
        a = [-F(99,92),F(31,1288),F(11,644),-F(29,1288),-F(11,322),
             -F(32,161),F(1,5152),-F(1,161),F(132,161)]
    elif k==4:
        a = [-F(603,532),F(27,1064),F(9,532),-F(17,1064),-F(1,38),
             -F(8,133),F(5,8512),-F(1,266),F(16,19)]
    else:
        assert k==5
        a = [-F(75,64),F(1,28),F(23,1344),-F(1,84),-F(1,42),
             -F(1,84),F(1,1344),-F(1,336),F(139,168)]
    scale = lcm(*(x.denominator for x in a))
    z = [int(x*scale) for x in a]
    def value(row):
        return sum(x*y for x,y in zip(z,row,strict=True))
    for rho,s in product((-7,-3,1,5,9),(-1,0,1)):
        assert value([1,0,rho*rho,0,rho,abs(s),128*s,4*s*rho,int(rho in (-3,5))])<=0
    for t,j in product(range(-127,129,4),(-1,0,1)):
        assert value([0,1,-128*abs(j),t*t,-4*t*j,0,-r*t,-r*j,0])<=-2*scale*abs(j)
    cap = -2048-2048*(a[0]+a[1])-16384*a[3]-r*r*a[5]
    assert a[8]>0
    print('Odd k',k,'scale',scale,'coefficients',*z)
    return a[8],cap


def even():
    for g in product(range(5),repeat=4):
        for n in range(3):
            r=[-1]*n+[1]*(4-n)
            y=[(4*i-1)*j for i,j in zip(g,r)]
            def proj(a,b):
                return 4*sum(i*j for i,j in zip(a,b))-sum(a)*sum(b)
            c=sum(i%2 for i in g)
            e=sum(i*(4-i) for i in g)
            loss=-(14*proj(r,r)-2*proj(y,y)+12*proj(y,r)-4*284*e+4*780*c)
            assert loss>=0 and (n==1 or loss>=4*24*c)
    for x,v in product(range(-64,65),(-1,0,1)):
        g=x-2*v
        o=int(x%2==0)
        b=o*(-7*x*x+64*g*g-48*x*g)+43*(1-o)-71*x*x+284*x*v
        assert b <= 256*abs(v)
        assert 256*abs(v)-b >= 28*((x*x//4 if o else 1)-abs(v))
    assert F(256*1024+71*4096-43*512-284*128,1008)==F(1472,3)
    print("Even p=512, all 1875 fibre states and 387 signed spectral states checked")


def fwht(a):
    b=a[:]
    k=1
    while k<len(b):
        for i in range(0,len(b),2*k):
            for j in range(i,i+k):
                b[j],b[j+k]=b[j]+b[j+k],b[j]-b[j+k]
        k*=2
    return b


def small_sets(j,z,J=(),Z=(),d=2,S=(0,1,2,3)):
    """Each new point either lies in the
    existing span or can be chosen as the next basis vector."""
    if j==z==0:
        yield J,Z,d
        return
    for x in range(1,(1<<d)+1):
        if x in S+J+Z:
            continue
        dim=max(d,x.bit_length())
        if z:
            yield from small_sets(j,z-1,J,Z+(x,),dim,S)
        else:
            yield from small_sets(j-1,z,J+(x,),Z,dim,S)


def rank_two():
    # H=hat T/16. Each lift to 11 bits has multiplicity 2048/N.
    # The coefficients are constant on the corresponding classes.
    def test(J,Z,d):
        N=1<<d
        a=[3]*4+[0]*(N-4)
        for x in J:
            a[x]=2
        for x in Z:
            a[x]=4
        a=fwht(a)
        assert all(x%4==0 for x in a)
        H=[(x//4)%4 for x in a]
        assert H[0]==2
        psi=[(0,1,0,-1)[x] for x in H]
        base=[(0,3,4,3)[x] for x in H]
        def lower(h):
            y=[i for i in range(N) if (i&h).bit_count()%2==0]
            t=[0]*N
            for i in y:
                t[i]=psi[i]
            Q=fwht(t)
            cap=sum(Q[i] for i in J)
            cap+=sum(max(0,Q[i]) for i in range(4,N) if i not in J+Z)
            return 3360+(2048//N)*sum(base[i] for i in y)-2*(128//N)*cap
        if lower(0)>7424:
            return 0
        if any(lower(h)>5888 for h in range(1,N)):
            return 1
        assert d==5 and Z==(4,) and sorted(J)[1:]==[8,16,28] and min(J) in (5,6,7)
        # Try psi=hat(1_S)/4 - hat(1_J)/2 + hat(1_Z).
        p=[0]*N
        p[:4]=[1]*4
        for x in J:
            p[x]=-2
        p[4]=4
        a=fwht(p)
        assert all(x%4==0 for x in a)
        psi[:]=[x//4 for x in a]
        assert all(x==((0,1,0,-1)[y]) or (y==0 and abs(x)==2) for x,y in zip(psi,H))
        assert lower(0)==7456
        return 2
    for z in range(1,4):
        counts=[0]*3
        for J,Z,d in small_sets(6-2*z,z):
            counts[test(J,Z,d)]+=1
        print('Rank two w=928, z0',z,'full, hyperplane, final exclusions:',*counts)


def rank_eight():
    # A second projection, now along the radical of the quadratic sign.
    a=(-2736342,506616,-254448,331056,-36784,-86868,43434,
       2026464,-50597,3477,39216,-1216)
    scale=2489608
    def dot(row):
        return sum(x*y for x,y in zip(a,row,strict=True))
    for s,r in product((-1,0,1),(-7,-3,1,5,9)):
        assert dot((1,0,abs(s),s,s*r,r,r*r,int(r in(-3,5)),0,0,abs(s)*r,abs(s)*r*r))<=0
    local=[]
    for t,j in product(range(-127,129,4),(-1,0,1)):
        w=-a[3]*t//8-4*a[4]*j-4*a[5]*t*j-128*a[6]*abs(j)+a[8]*t*t+2*scale*abs(j)
        local.append((t,j,w))
    # Maximize the additive part at each pair of running totals.
    dp={(0,0):0}
    for _ in range(8):
        new={}
        for (T,J),m in dp.items():
            for t,j,w in local:
                key=T+t,J+j
                if key not in new or new[key]<m+w:
                    new[key]=m+w
        dp=new
    for (T,J),m in dp.items():
        assert m+a[1]+a[9]*T*T-a[10]*T*J//2-16*a[11]*J*J<=0
    const=-2048*scale-dot((2048,256,256,0,0,0,0,0,16384,16384,0,0))
    assert F(a[7],scale)==F(13332,16379) and F(const,scale)==F(7978752,16379)
    print('Rank eight fibre totals',len(dp),'bound 16379D + 13332c <= 7978752')


def odd_H():
    # w=920, remaining even cases at D=408.
    for k in (1,2):
        S=(0,1,2,3) if k==1 else (0,1,2,4,8,15)
        total=0
        for z in range(1,4-k):
            j=(5 if k==1 else 2)-2*z
            for J,Z,d in small_sets(j,z,d=2*k,S=S):
                N=1<<d
                W=fwht([3*(i in S)+2*(i in J)+4*(i in Z) for i in range(N)])
                assert all(x%4==2 for x in W)
                H=[(x//2)%8 for x in W]
                assert H[0]==3
                Q=fwht([4-x for x in H])
                cap=sum(Q[i] for i in J)+sum(max(0,Q[i]) for i in range(N) if i not in J+Z+S)
                floor=115**2+2*115-15+(2048//N)*sum(x*(8-x) for x in H)-2*(256//N)*cap
                assert floor>29440
                total+=1
        print('w=920 D=408 rank',2*k,'exceptional lists excluded',total)


def rank(v):
    pivots={}
    for i in v:
        while i and i.bit_length() in pivots:
            i^=pivots[i.bit_length()]
        if i:
            pivots[i.bit_length()]=i
    return len(pivots)
def ten():
    fixed={0,1,2,4,8,16}
    S=fixed|{3,5,6,31}
    expected=set()
    for choice in combinations(sorted(set(range(32))-fixed),4):
        T=fixed|set(choice)
        if reduce(xor,T):
            continue
        gram=[reduce(xor,(x for x in T if (x>>i)&1)) for i in range(5)]
        if rank(gram)==2:
            expected.add(choice)
    assert len(expected)==80
    # Normalize the same S using different affine bases.
    for base in permutations(sorted(S),6):
        tab={base[0]:0}
        for j,x in enumerate(base[1:]):
            tab.update({i^x^base[0]:v+(1<<j)for i,v in tab.items()})
        if len(tab)<32:
            continue
        choice=tuple(sorted({tab[x]for x in S}-fixed))
        expected.discard(choice)
        if not expected:
            break
    assert not expected
    S=tuple(sorted(S))
    for z in range(1,3):
        total=0
        low=10**9
        for J,Z,d in small_sets(4-2*z,z,d=5,S=S):
            N=1<<d
            data=[0]*N
            for i in S:data[i]=3
            for i in J:data[i]=2
            for i in Z:data[i]=4
            W=fwht(data)
            assert all(x%4==2 for x in W)
            H=[(x//2)%8 for x in W]
            assert H[0]==3
            Q=fwht([4-x for x in H])
            cap=sum(Q[i] for i in J)+sum(max(0,Q[i]) for i in range(N) if not data[i])
            floor=115**2+2*115-15+(2048//N)*sum(x*(8-x) for x in H)-2*(256//N)*cap
            assert floor>29440
            low=min(low,floor)
            total+=1
        print('w=920 D=412 b=10 z0',z,'lists excluded',total,'minimum bound',low)


def main():
    even()
    rank_two()
    rank_eight()
    odd_H()
    ten()
    for k in range(6):
        a,h=odd(k)
        c0=[76,94,94,94,96,96][k]
        b=2*k+2 if k else 0
        d=4*((h-a*c0)//4)
        w=8*((16*d-16-12*b)//56)
        if not k and w%16==0:
            w-=8
        print('D +',a,'c <=',h,'; c >=',c0,'gives D <=',d,'and w <=',w)
        print('c ceilings at D >= 320,338,340:',*[2*((h-j)//(2*a))for j in (320,338,340)])
    for k in (1,2,3):
        # Average derivative bound for c <= 92.
        assert 16*1024 + 128*(3*4**k//2) < 32*1024
    assert 94**2+7*62**2+256*14**2+(2040-256)*6**2 < 2048*80
    print('Derivative and Parseval exclusions checked')
    assert 420+3*100/4>448
    assert 414+F(65,84)*100 > F(1472,3)
    for u in range(0,33,2):
        for v in range(33):
            assert max(0,u+v-1)+max(0,abs(u-v)-1)<=2*max(u-1,0)+(v*v-v%2)//2
        assert max(u-1,0)<=F(u*u,6)+F(bool(u),3)
    assert F(1228+384+256,4)-32<408+36
    assert all(any((1+a[i]+a[j])%2 for i,j in ((0,1),(1,2),(2,0))) for a in product((0,1),repeat=3))
    for c in range(76,85,2):
        assert 2048*c>c*c+2047*64
        assert max((c-a)//2 for a in range(10,c+1,2) if (c-a)%4==0)<=36
    assert 960-2*408-3*76//2<128
    assert 1664-7*408//2-3*76<48
    assert (256-3*76)//4<8
    assert 88**2+2047*64<2048*88
    assert 3360+4*1024>7424 and 3360+4*512+3*1024>7424
    assert 2*80**2<2048*80
    print('Empty section inequalities and symplectic pair contradictions checked')


if __name__=='__main__':
    main()
