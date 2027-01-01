"""Check the weighted inequality in uncoupled.md with integer arithmetic."""
from itertools import product

count=0
for X,Z,nu in product(range(-18,19,2),range(-17,18,2),(0,1)):
    T=X//2%2
    r=1-2*T
    if (Z-r)%8:
        continue
    F=(X-2*T)//4%2
    D=F*(1-T)
    P=((X-2*T-4*F)//8+T*F)%2
    Jp=(Z-r)//8%2
    B=(P+Jp+(1+nu)*D)%2
    h=(-1)**F
    dx=256-(X-2*T*h)**2
    dz=256-(Z-r)**2
    L=dx+dz+4*(-1)**nu*(1-T)*h*X
    assert L>=-64*(1-T)+80*D+144*B+48*(B^D)
    count+=1
assert 28*2048+112*240+96*(456-240)==51*2048+512
assert -16*2048+80*240+144*368+48*464==30*2048+256
print('Missing-cell inequality verified on',count,'residue-compatible triples.')
