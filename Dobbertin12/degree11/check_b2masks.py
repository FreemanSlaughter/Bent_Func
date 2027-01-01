import numpy as np
x=np.arange(1024)
q=((np.bitwise_count(x).astype(int)+1)//2-1)%2
L=(x&1)*(1^(x>>1&1)^(x>>2&1))
ms={}
for i0 in range(2048):
 fp=np.bitwise_count(x&(i0%1024)).astype(int)%2^(i0//1024)
 ms[fp.tobytes()]=i0
ys=x+np.bitwise_count(x).astype(int)%2*1024
maps=[]
for a,b1 in [(0,11),(1,2)]+[(i,i+1)for i in range(3,10)]+[(0,1)]:
 y=ys.copy()
 for i0,j in ([(0,1),(11,2)]if a==0 and b1==1 else [(a,b1)]):
  y^=(((y>>i0)^(y>>j))&1)*((1<<i0)^(1<<j))
 y=(y^(y>>11)*4095)%1024
 assert not (q[y]^q).any()
 maps.append(y)
seen=set();cases=[]
for j in range(2048):
 if j in seen:continue
 y=[j]
 for i in y:
  if i in seen:continue
  seen.add(i)
  M=L^np.bitwise_count(x&(i%1024)).astype(int)%2^(i//1024)
  y.extend([ms[(L^M[m0]).tobytes()] for m0 in maps])
 cases.append((j%1024,j//1024,int(M.sum()),int((q^M).sum()),len(set(y))))
assert sum(c[-1] for c in cases)==len(seen)==2048
for mask,b,m,u,k in cases:
 if m==512 and u==528:print(mask,b)
