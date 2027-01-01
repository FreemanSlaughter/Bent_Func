from itertools import combinations,product
from collections import Counter
def span(b):
 h=[0]
 for x in b:h+=[a^x for a in h]
 return h
def spaces(n,d):
 if d==0:yield ();return
 for b in spaces(n,d-1):
  s=span(b)
  for a in range(max(s)+1,1<<n):
   if a==min(a^x for x in s):yield (*b,a)
def aff(n,d):
 for b in spaces(n,d):
  s=span(b)
  for x in range(1<<n):
   if x==min(x^v for v in s):yield [x^a for a in s]
def rank4(m):
 return sum((m>>a&1)*(m>>(5-a)&1) for a in range(3))%2
def typ(m,R=33):
 k=(rank4(m),rank4(m^R))
 return "0" if not m else 'ABC'[sum(k)]
found={}
for d in range(6):
 for L in aff(5,d):
  key=''.join(sorted(typ(m) for m in L))
  cost=4*sum('0ABC'.index(i)+3 for i in key)/len(L)
  if 100*cost<1636:found[key]=cost
assert found=={'0':12,'A':16,'0A':14,'0B':16,'AA':16,'0AAB':16,'AAAA':16}
print('Rank-four factor, possible patterns and minima',found)
