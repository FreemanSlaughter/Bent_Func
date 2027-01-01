"""Integer comparisons for the quadratic sections in switch512.md."""
from itertools import combinations
from collections import Counter
import numpy as np
from check_switch544 import E, L, Y, A, Q, bits, walsh, monomials

T = Y.T @ Y % 2
unit = [0,1,2,4,8,16,32,63]
g = bits(15).T @ monomials(Y) % 2
mins = []
for i in range(2):
    costs = ((Q == i).sum()-abs(walsh((1-2*(g ^ A))*(Q == i))))//2
    mins.append(costs.min(1))
    if i == 0:
        assert sorted(costs[0])[:2] == [1,15]
    else:
        assert list(np.where(costs[0] == 7)[0]) == unit
        assert min(costs[0][costs[0] > 7]) == 13
    assert (np.sort(costs[costs.min(1) == (3 if i else 5)])[:,1] >= (9 if i else 11)).all()
hist = Counter(zip(*(a.tolist() for a in mins)))
assert hist[1,7] == 2 and hist[5,3] == 112
assert all((a,b) in [(1,7),(5,3)] or (a>=7 and b>=5 and a+b>=14) for a,b in hist)
print('Paired section minima', sorted(hist.items()))

def top(x):
    return sum(int(x[0]^x[1<<i]^x[1<<j]^x[(1<<i)+(1<<j)]) << k
               for k,(i,j) in enumerate(combinations(range(6),2)))

def opt(i, side):
    a = (A ^ g[i]) ^ T
    x = a @ (Q == side)
    y = np.minimum(x, (Q == side).sum()-x)
    return [a[j] ^ int(x[j] != y[j]) for j in np.where(y==y.min())[0]]

def triangle(i,j,k):
    return top(T[i^j]*T[i^k])

good = {triangle(i,j,k) for i,j,k in combinations(unit,3)}
assert len(good)==56
assert good | {p ^ top(Q) for p in good} == set(np.where(mins[0]==5)[0])
assert all(not (x ^ A ^ T[i]).any() for i,x in zip(unit,opt(0,1)))
assert np.array_equal(opt(0,0)[0], A)

def scenario(s,n,side):
    a = E[0] ^ side
    r = Q ^ a[:,None]
    m = L ^ int((r ^ T[s] ^ L[:,None]).sum()!=n)
    assert (r ^ T[s] ^ m[:,None]).sum() == n
    return a,m,r*(1-(m[:,None]^T[s]))

def deficit(x,n=528):
    return 32*n-4*np.maximum(0,abs(walsh(x.reshape(-1,1024)))-16).sum(axis=1)
planes=sorted({top(T[i]*T[j]) for i,j in combinations(range(1,64),2)})
assert len(planes)==651

def compare(vv):
 qf=((T[None,:,:]^g[planes,None,:]).astype(int))
 qf=np.concatenate([qf,1^qf],axis=1)
 assert (qf@(1-A)).min() == 11
 w=qf.sum(axis=2)-qf@A

 # for chosen P, all four support flats on s
 charges=[]
 for m in [0,1]:
  mask=Q*(vv==m)
  ds=qf@((vv==m)*1)
  penalties=np.where(ds==8,192*ds,999999)
  low=np.full(len(planes),999999)
  for j in range(16):
   y0=qf[:,8*j:8*(j+1)]
   ret=(224*(y0^A)@Q)[:,:,None]+(32*(1-8*(y0^A))*mask)@qf.transpose(0,2,1)+penalties[:,None,:]
   low=np.minimum(low,np.min(ret,axis=(1,2)))
  charges.append(low)
 for number in [2,4,6]:
  cs=224*8+4*192*w.min(axis=1)+charges[0]*number+charges[1]*(8-number)
  assert min(cs)>=26368
for vv in [T[1],T[3],T[7]]: compare(vv)
print("Varying restricted polar lower bound 26368")

def wedge():
    for s in [1,3,7]:
        for l in range(1,64):
            if l > (l^s):
                continue
            p = top(T[l]*T[s])
            if mins[1][p]>5:
                continue
            assert mins[1][p]==3 and s!=7
            assert p in good
        f = np.vstack([A^T,A^T^1])
        for m in [0,1]:
            h=(1-Q)*(T[s]==m)
            val=224*(f@(1-Q))+32*((1-8*f)@h)
            assert np.delete(val,[0,s,64,64+s]).min()>=1440
            val=224*(f@Q)+32*((1-8*f)@(Q*(T[s]==m)))
            assert val.min()>=416
    best=99999
    for s,b,p in [(1,2,triangle(0,1,2)),(3,1,triangle(0,1,2)),(3,5,triangle(1,2,4))]:
        for side in [0,1]:
            a,m,supp=scenario(s,528,side)
            k=np.where(a[:,None],opt(p,1)[0],A)
            for level in [0,1]:
                for val in [0,1]:
                    D=np.array([T[b],1-T[b]])
                    h=(Q==level)*(T[s]==val)
                    f=g[p*level]^A^T
                    f=np.vstack([f,1^f])
                    cost=224*(f@(Q==level))[:,None]+32*((1-8*f)*h)@D.T
                    base=224*(1+2*level)
                    assert cost.min()>=base-64
                    assert cost[np.where((f ^ opt(p*level,level)[0]).sum(1)==64)].min()>=base-64+2112
            for j,k1 in combinations(range(16),2):
                x=supp*(1-2*(k^L[:,None]))
                x[[j,k1]]*=1-2*T[b]
                x=np.tile(x,(4,1,1))
                x[:,j]*=(1-2*bits(2)[0])[:,None]
                x[:,k1]*=(1-2*bits(2)[1])[:,None]
                best=min(best,int(deficit(x).min()))
    print('Changing polar, two exceptional slopes, minimum deficit',best)
    assert best>3584

wedge()

# Label signs modulo affine modulations, fixing the origin and the unit vectors.
signs=1-2*((bits(11).T@np.eye(16,dtype=int)[[i for i in range(16) if i.bit_count()>=2]])%2)
all_flips=1-2*np.vstack([np.zeros(16,int),np.eye(16,dtype=int)])
lin=(E.T@E)%2
lin=np.vstack([lin,1^lin])
def signs_test(n,p):
    arbitrary=single=split=99999
    for side in [0,1]:
        for s in range(1,64):
            a,m,supp=scenario(s,n,side)
            for j,f in enumerate(opt(p,1)):
                # Under S7 the seven nonzero optimal linear forms are equivalent.
                if j>1:
                    continue
                x=supp*(1-2*np.where(a[:,None],f,opt(p,0)[0]))
                y=x*(1-2*L[:,None])
                single=min(single,int(deficit(y*all_flips[:,:,None],n).min()))
                if p==0:
                    split=min(split,int(deficit(y*(1-2*(lin*a*m))[:,:,None],n).min()))
                    freq=Counter(tuple(row) for row in walsh(x).T)
                    d=32*n-4*np.maximum(0,abs(walsh(signs[:,None,:]*np.array(list(freq))))-16).sum(axis=2)@np.array(list(freq.values()))
                    arbitrary=min(arbitrary,int(d.min()))
    print('n, polar, single flip',n,p,single)
    if p==0:
        print('Arbitrary signs, split',arbitrary,split)
        assert arbitrary>=4608
        assert single> (5888 if n==528 else 1440)
        assert split> (5888 if n==528 else 1024)
    else:
        assert single> (5856 if n==528 else 992)

for n in [496,528]:
    for p in [0,triangle(0,1,2),triangle(1,2,4)]:
        signs_test(n,p)
