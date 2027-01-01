"""Pointwise checks for the degree-eleven linear case."""
from itertools import product

checked = 0
for c,d in product(range(-35,36,4), repeat=2):
    if abs(c+d)>34 or abs(c-d)>36:
        continue
    checked += 1
    u,v = ((x-1)//4 % 2 for x in (c,d))
    h,g = ((x-1+4*b)//8 % 2 for x,b in ((c,u),(d,v)))
    L = (c-1)**2 + (d-1)**2 - 1024
    if u != v:
        assert 9*L <= 216-36*(c+d)+28*(-1)**u*(c-d)
        assert L <= 136-4*(c+d)-192*(h+g)
    else:
        assert L <= -224*u
        if u == 0:
            if h or g:
                assert L <= -384
            elif c%32!=1 or d%32!=1:
                assert L <= -512
            elif c==d==1:
                assert L==-1024
print('Checked',checked,'admissible ordered pairs.')
