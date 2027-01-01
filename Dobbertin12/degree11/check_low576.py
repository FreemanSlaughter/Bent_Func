"""H restriction and Z template for w=576, see biasedvar576.md."""
from itertools import combinations
import numpy as np
from check_r10pairs import rank
from check_bal10 import definitions

def wt(x):return np.bitwise_count(x).astype(int)
x=np.arange(1024)
y=np.arange(256)
lab=(x&1)*2+wt(x&126)%2
Y=np.array([x[lab==j]for j in range(4)])
assert np.all(Y^Y[:,0,None]==Y[0])
B,r,d,E=definitions(464)
L=(lab==2).astype(int)
BS=B[Y]
assert BS.sum(1).tolist()==[44,48,72,68]
for z in (0,1):
    t=r*(d-4*z*L)
    J=B^(z*L)
    assert np.all((t-1-4*J)%8==0)
    assert np.array_equal(t[J==0],1-8*(z*L*(wt(x)<=2))[J==0])
EE=(wt(Y[2])<=2).astype(int)
ev=np.vstack([np.ones(256,int),y>>np.arange(8)[:,None]&1])
assert EE.sum()==rank((((ev*EE)@ev.T%2)@(1<<np.arange(9))).tolist())==4
forms=wt(y[:,None]&y)%2
u=0
for i,j in combinations(range(1,256),2):
    if i^j<j: continue
    v=forms[i]+2*forms[j]
    assert max(np.bincount(v[BS[3]>0],minlength=4))<=32
    u+=4
assert u==43180
print('B label counts',BS.sum(1),'Gram rank four and',u,'flat bounds verified')
