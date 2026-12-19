"""Reevaluate the last six survivors directly in the original coordinates.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from diagonal14 import basis, xor, bits, project
from invariant14 import S, orbit

# Each entry is (triple projection C, solver code). Q=1 and D=5.
# Reproduce the codes by changing if(i==N) to if(i>=10) at the output
# line of screen14.cpp. Keep other tests unchanged and inspect stdout
# before the driver's final parsing.
last=[(9,840176475332232315),(9,841954454219605115),
      (15,1009241018366859729),(15,937974925933844945),
      (18,268546078227119526),(18,372770607295446438)]
freq=[0,1,3,5,9,17,33,65,129,7,11]
lifts,K=basis()
print('C, solver code, orbit mask, then signed Walsh coefficients at', *freq)
for c,y in last:
    z=1+(c<<3)+(5<<8)
    mask=lifts[z]^xor(K[i] for i in bits(y%2**60))
    assert project(mask)==z
    terms=[x for i in bits(mask) for x in orbit(S[i])]
    sign=[1-2*(sum((x&t)==t for t in terms)%2) for x in range(16384)]
    w=[sum(s*(-1)**((u&x).bit_count()%2) for x,s in enumerate(sign)) for u in freq]
    print(c,y,mask,*w)
    assert all(abs(x)==128 for x in w[:-1]) and abs(w[-1])!=128
