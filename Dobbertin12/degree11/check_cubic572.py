"""Check the eight-bit identification and the strict cubic bound at 572."""
from check_b572 import *
z=y^((wt(y&3)%2)*255)^3
assert np.array_equal(p(z)%2,Q)
assert np.array_equal(np.isin(p(z),[0,1,4]), A^P^Q*(1^wt(y&3)%2))
assert len(set(z))==256
forms=wt(y[:,None]&y)%2
c=total=0
for i,j in combinations(range(1,256),2):
 if (i^j)<j:continue
 for k in range(j+1,256):
  if min(i^k,j^k,i^j^k)<k:continue
  total+=1
  lab=forms[i]+2*forms[j]+4*forms[k]
  a=np.bincount(lab[A>0],minlength=8)
  assert a.max()<=16
  if a.max()<16:continue
  b=np.bincount(lab[B[3]>0],minlength=8)
  assert b.max()<=26
  if b.max()<26:continue
  for x,y0,z0 in product(np.where(a==16)[0],np.where(a==16)[0],np.where(b==26)[0]):
   h=((lab==x)^(lab==y0)^(lab==z0))
   c+=1
   assert gram(E^(h*B[2]))>0
assert (total,c)==(97155,7)
print('Cubic normal spaces, equality triples',total,c)
