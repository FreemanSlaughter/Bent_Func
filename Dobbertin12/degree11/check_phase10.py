from collections import Counter
def fw(A):
 a=A[:]
 h=1
 while h<len(a):
  for k in range(0,len(a),2*h):
   for i in range(k,k+h):
    a[i],a[i+h]=a[i]+a[i+h],a[i]-a[i+h]
  h*=2
 return a
sym=lambda x:1 if x.bit_count() in (0,1,2,7,8,9,10) else 0
from itertools import product
def q(x):
    return x.bit_count()//2%2
def minimum_checks():
    table=fw([(-1)**(sym(x)+q(x)) for x in range(256)])
    assert {i for i,v in enumerate(table) if v==68}=={0,255}|{255^(1<<i) for i in range(8)}
    assert -68 not in table
    for x in range(256):
        for a in [255]+[1<<i for i in range(8)]:
            b=q(x^a)^q(x)^q(a)
            assert q(a)==0 and sym(x^a*b)==sym(x)
        for u,v in product(range(2),repeat=2):
            t=(x^((u^v)*255))|(u<<8)|(v<<9)
            assert q(t)==q(x)^u*v
            assert sym(t)==sym(x)^u*v*(q(x)^x.bit_count()%2)
    spec=fw([(-1)**sym(x) for x in range(1024)])
    assert spec[0]==560
    assert {i for i,w in enumerate(spec) if abs(w)==96}=={i for i in range(1024) if i.bit_count() in (1,2,9,10)}
    assert all(abs(w) in (0,16,96) for w in spec[1:])
    print("Minimum ten-bit representative, spectrum and symplectic change verified.")
minimum_checks()

# q has rank ten, T vanishes. Values for z0 use a flat through 0.
rows=[]
preliminary = 0
for b in [0,128,192,224,240]+list(range(256,641,4)):
    z={0:64,128:32,192:16,224:8,240:4}.get(b,1)
    for c in range(256,537,4):
        e=(960-2*z-3*(b+c)//2)//4*4
        if 18*e<3*b-128+4*z:continue
        if 28*e<768-c:continue
        limit=b+c-(b*c+1023)//1024
        assert limit<=536 and (limit<536 or b==0)
        for w in range(464,limit+1,4):
            if not b and w!=c:continue
            if w==536:
                assert not b and c==536 and e<=28
                assert 12*e<4*232 and 32*e+96<4*260+8*140 and 44*e+312<12*268
                continue
            if w==532:
                if 12*e<4*(w+c-b)-8*162-928:continue
            elif w in (464,520,528):
                p,r={464:(12,0),520:(32,96),528:(44,96)}[w]
                if p*e+r<2*w+4*(c-b):continue
            else:continue
            if (1024*(2*(b+c)-532-w)<2*b*c) and w<532:
                if 18*e<3*b-128+4*z+c:continue
            if b<256:
                assert b in (192,224,240) and w==464 and c<368
                if b==240:assert (w+b-c)//2>188
                continue
            assert w==464 and 8*(1024*(b+c)-b*c)<1024*(8*532-68) and c<=316 and b+c<=604
            preliminary += 1
            if 18*e<3*b-128+4*z+c or b%8 or c%8:continue
            rows.append((b,c,w))

pairs=set((b,c) for b,c,_ in rows)
print("Degree-nine necessary triples by minimum weight",sorted(Counter(w for b,c,w in rows).items()))
print("Weight pairs",len(pairs))
for name,vals in [('b',[b for b,c in pairs]),('c',[c for b,c in pairs]),('sum',[b+c for b,c in pairs])]:
    print(name,min(vals),max(vals))
assert preliminary == 183 and len(rows) == len(pairs) == 47
assert all(256<=c<=312 and 256<=b<=336 and 536<=b+c<=592 for b,c in pairs)
print(rows)
