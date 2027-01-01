"""Exact arithmetic for scalar1024.md. Requires the earlier lowzu8 comparison."""
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as F
from functools import cache
with redirect_stdout(StringIO()):
    from check_lowzu8 import kept, price, root, pair

@cache
def moment(a,r,tail):
    def value(x):
        return max(x-16,0) if tail else x
    return 128*max(value(x)+(value(y)-value(x))*F(a-x*x,y*y-x*x)
                   for x in range(r,17,8) for y in range(x+8,265,8)
                   if x*x<=a<=y*y)

def norm(s,e,i,r):
    t=F(abs(s-2*e),2**i)
    bounds=[128*root(s)]
    for p in range(r,24,8):
        gap=4**i*(t-p)*(t-p-8) if t>p+8 else 0
        bounds.append(F(256*(s+p*(p+8))-gap,2*(2*p+8)))
    return min(bounds)

def mismatch(i,j):
    return min([46,56,58,60,66][h] + 64-(64>>b)-j
               for h in range(5) for b in range(1,5) if h+i+b>=2*max(h,i,b))

out={}
def test(m,a,tau):
    i,k=divmod(m,10)
    s=256-a
    j={14:60,23:62,24:62}.get(m,price(i,k))
    d=2+2*(i if tau else k)
    lo=max(d,24 if a==64 else 10 if m==22 else 0)
    bs=min(root(s),pair(0,k,a))+min(root(s),pair(i,4,a))
    for e in range(lo,s+1,2):
        r=2*e%8
        t=r^(4*tau)
        one=max(0,18*a-moment(a,r^4,False)-moment(a,t^4,True))
        zero=max(0,18*s-128*bs-36*e,18*s-norm(s,e,0,r)-norm(s,e,i,t))
        base=56*j+14*a+28*e+zero+one
        if base+24*d>6256:
            continue
        assert base+24*(d+mismatch(i,j))>6256
        w=[0,0,0,4,10][k]
        v=[0,0,16,32,46][i]
        n=max(d,w,v-e+w)
        if m==24:
            assert base+112+24*n>6256
            n=max(n,w+4)
        if i==1:
            assert base+24*(56-e)>6256
            n=max(n,min(e,32-e+w))
        slack=6256-base-24*n
        if slack<0:
            continue
        cap=n+int(slack//24)
        jcap=j+int(slack//56)
        if m==13:
            assert one>=512 and jcap<=58
            assert e<=8 or (24<=e<=32 and a==112 and cap<=15)
            assert e==24 or e<=8 or cap<=11
            assert cap+e<=39
        if m in (22,32):
            assert one>=341 and n>=6
            if m==22: assert jcap<=61 and 14<=e<=42 and cap<=13
            else: assert 26<=e<=34 and cap<=7
        out.setdefault((m,a),[]).append((e,n,cap,jcap))

for m,h,a in kept:
    if m==4 or m==40: continue
    i,k=divmod(m,10)
    traces=[i%2] if i+k==4 else [0] if m in (14,41) else [0,1]
    for tau in traces:
        test(m,a,tau)

assert set(out)=={(13,112),(13,128),(22,96),(32,96),(31,64),(41,64)}
for (m,a),rows in sorted(out.items()):
    e,n,c,j=zip(*rows)
    print(m,a,'e',sorted(set(e)),'n',min(n),max(c),'j at most',max(j))
print('All applicable mismatch tests strict. See scalar1024.md for the six remaining rows.')

# Last ten-error comparison in span zero.
from collections import Counter
from check_lowzu8 import zceil
assert [18*a-zceil(a) for a in (120,136)]==[800,976]
signed=[0 if x.bit_count()&2 else (-1 if x.bit_count() in (0,1,8) else 1)
        for x in range(256)]
hist=Counter(abs(sum(c*(-1)**((x&u).bit_count()) for x,c in enumerate(signed)))
             for u in range(256))
assert hist=={116:1,20:45,4:210}
print("Ten errors, transform magnitudes",hist)

# Nonminimum span-zero j floor. Optimize the two levels separately.
for a in (120,136):
    s=256-a
    for e in range(10,s+1,2):
        base=56*54+14*a+28*e+18*a-zceil(a)
        if base+240>6256: continue
        assert a==120 and e<=18
        assert base+24*(10+56+32-54)>6256
        assert base+24*(56-e)>6256 and base+24*(42-e)>6256
        d1=max(0,18*s-2*norm(s,e,0,2*e%8),{10:592,12:176}.get(e,0))
        assert base+24*e+d1>6256
print('Span zero, j at least 54 excluded.')
