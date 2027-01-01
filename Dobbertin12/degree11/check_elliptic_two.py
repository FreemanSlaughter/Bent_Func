"""Integer checks for d = 2 and zero internal cubic at weight 1280."""
from itertools import combinations

def counts(d,vec):
    # Two arrays of inactive and active multiplicities (zero, low, high).
    r = 16 >> d
    v = vec
    profiles = set()
    for z in [None,*set(v)]:
        w = v.copy()
        if z is not None:
            w.remove(z)
        for h in range(len(w)+1):
            for f in set(map(sum,combinations(w,h))):
                i, j = z or 0, 0 if z is None else r-z
                profiles.add(((i,6-i-f,f),(j,10-j-r*h+f,r*h-f)))
    return profiles

def profiles(d,K,vec):
    r = 16 >> d
    allowed = {0,4,6,7,*range(8,17)}
    for F,A in counts(d,vec):
        f = F[2]+A[2]
        if f not in allowed:
            continue
        for z in [0,r]:
            for h in range(0,17-z,r):
                if h not in allowed:
                    continue
                J = (z,16-z-h,h)
                if z and F[0]+A[0] and f!=h:
                    continue
                if (f==0) != (h==0):
                    if max(f,h) not in [8,12,14,15,16]:
                        continue
                    if f==8 and F[2] not in [2,4]:
                        continue
                cost = 16+sum(t*(u+v) for t,u,v in
                              zip([96*K,224,336],J,F))
                cost += A[0]*(320+96*K)+A[1]*(64+96*K)+A[2]*112*(1-K)
                if cost > 5824:
                    continue
                yield J,F,A,5824-cost

def profiles_two(K):
    result=set()
    for vec in [[0,2,2,2],[1,1,1,3]]:
        result.update(profiles(2,K,vec))
    return sorted(result)

def check():
    for K in [0,1]:
        print('K nonzero:',bool(K))
        for J,F,A,b in profiles_two(K):
            h, f = J[2], F[2]+A[2]
            # Minimum extra J charge. When K != 0 this includes
            # a possible reduction due to cells already surcharged.
            gap = (448-96*K) if J[0] and not h else 0
            if K:
                assert gap+112*max(0,A[2]-4)>b
                assert gap+48*max(0,8-h)+112*max(0,A[2]-6)>b
                assert J[0] or 48*J[1]>b
                assert F[0]+A[0] or gap+112*A[2]>b
                if (h==0 and f not in [0,8,16]) or ((h in [4,12]) != (f in [4,12])):
                    continue
                s = 4
            elif h+f:
                s = 4 if h*f==0 or (h,f)==(4,4) else 5
            else:
                s = 3 + int(not J[0]) + int(not (F[0]+A[0]))
            if not K and (h,f)==(4,4) and F[0]:
                gap=224
            for j in range(5):
                n = 8-(8>>j)
                odd = max(gap,224*n-112*min(h,n))
                for i in range(6):
                    m = i+int(i>0)
                    even = 224*m-112*min(m,F[2])+ (0 if K else 224*max(0,m+F[0]-6))
                    if odd+even>b:
                        continue
                    shifted = 5824-b-A[0]*320-A[1]*64-A[2]*16*(1-K)+odd+even
                    if (shifted-64)**2 > 256**2*10*(1<<(s+i+j)):
                        continue
                    if not (f+h) and s+i+j<=5 and shifted>4416:
                        continue
                    print('J,F,A =',J,F,A,'j,i =',j,i,'allowance =',b,'shifted =',shifted)
if __name__=='__main__':
    check()
