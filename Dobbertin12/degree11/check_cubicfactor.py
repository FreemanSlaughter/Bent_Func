"""Check the cubic weights strictly between 256 and 512 with a linear factor."""
from check_cubicplanes import ten
from check_cubicflat import allowed, light
from collections import Counter

def low(d):
    return d in (0,64,96,112,120) or d>=128

def pair(i,a,d):
    if i==5: return ten(a,d)
    if i==4: return allowed(a,d)
    return 512*(a+d)-a*d>=512*[0,0,64,128][i]

def zeroes(i,d):
    if d==0: return [0,0,0,16,40,66][i]
    h={64:4,96:2,112:1}.get(d,0)
    if not h: return 0
    floor=[0,0,0,0,8,20][i]
    return ((2**h-1)*floor+2**(h-1)-1)//2**(h-1)

def budget(i,j,meet):
    # p*d0+8*d1 <= 8*upper
    if i==5:
        if j==5: return 8,480
        return 7,224+16*2**j-4**j//2  # j=0 rounded up
    return 8,16*(2**i+2**j)-32-64*meet

def check():
    kept=Counter(); rows=[]
    for i in range(6):
        for j in range(i+1):
            for k in range(max(2,i-j),min(5,i+j)+1):
                w=512-(512>>k)
                for meet in range(1+int(i==j==4)):
                    p,upper=budget(i,j,meet)
                    base=1+7*w//16
                    limit=(8*upper-p*base)*4//(3*p)
                    for a in range(0,limit+1,4):
                        if not low(a): continue
                        vals=[[x for x in range(0,limit-a+1,4)
                               if low(x) and pair(r,a,x)] for r in (i,j)]
                        for d in vals[0]:
                            for e in vals[1]:
                                if d+e>limit-a: break
                                if i==j and d>e: continue
                                if i>=4 and 512*(d+e)-d*e<512*120: continue
                                z=zeroes(i,d)+zeroes(j,e)
                                if p*(4*base+3*a)+8*(3*(d+e)+4*z)>32*upper: continue
                                assert (i,j)==(4,4)
                                # Common-radical dimension 0,1,2. Disjoint
                                # supports require dim>=1. The sum polar
                                # vanishes on this radical.
                                for r in range(int(not meet),min(2,10-2*k)+1):
                                    if r<2:
                                        if (d,e) in ((0,120),(64,64)): continue
                                        if d==64 and e==96 and light(a,d): continue
                                    if r==2:
                                        # If the affine supports meet they
                                        # actually coincide.
                                        if meet: continue  # d0+d1<=224
                                        cost=17368-35*w//2-30*a-27*(d+e)-36*z
                                        floor=max(0,w//2-d-e)
                                        if light(a,d) and light(a,e):
                                            floor=d+e+w//2
                                        if cost<floor: continue
                                    kept[w,meet,r]+=1
                                    rows.append((w,meet,r,a,d,e,z))
    print('Weight, intersection flag, common radical dimension',sorted(kept.items()))
    assert kept=={(384,0,1):410,(384,0,2):30,(448,0,1):19}
    return rows

if __name__=='__main__':
    check()
