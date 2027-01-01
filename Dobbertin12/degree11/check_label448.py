"""Six-bit tests for label448.md, using the 10 label even channel."""
from check_switch544 import walsh, A, Q, L, Y, bits, monomials
import numpy as np

F=A ^ ((bits(15).T@monomials(Y))%2)
T=Y.T@Y%2
C=1-Q
u=(36-abs(walsh((1-2*F)*C)).max(1))//2
for basis in [[1,2,4],[3,5,9]]:
    planes=np.all(T[basis]==bits(3).T[:,:,None],axis=1).astype(int)
    assert (planes@A).max()==4
    p=np.minimum.reduce([(36-abs(walsh((1-2*(F^d))*C)).max(1))//2 for d in planes])
    idx=np.where(42*p+10*u<=124)[0]
    f=F[idx,None,:]^T[None,:,:]
    k=np.concatenate([f,1^f],axis=1)*C
    kk=k.sum(-1)
    i=(k@planes.T).max(-1)
    lo=np.minimum(7*kk-6*i,24+kk)
    good=idx[lo.min(1)*10+42*p[idx]<=124]
    print('Plane normals',basis,'before overlap',len(idx),'remaining',good.tolist())
    assert good.tolist()==[0,32767]
V=(1-L[:,None])*Q*(1-2*A)
d=64*280-4*np.maximum(0,abs(walsh(V.reshape(-1)))-16).sum()
assert d==7296
print('Ten-label pure cubic, final penalty',d)
