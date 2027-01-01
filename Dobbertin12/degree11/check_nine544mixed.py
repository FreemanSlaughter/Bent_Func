from itertools import combinations
from check_nine544five import phases,form,pols,hr,bits,sq,rank

def rk(h,d):
 return [rank([sum(1<<(x|y) for x in h if not x&y)for y in y0])for y0 in (bits(d),[a|b for a,b in combinations(bits(d),2)])]

for g,v in phases:
 good=[]
 for n in range(1,8):
  m,p=pols(form(g,v),n)
  d=2047^8^m
  assert min(map(hr,p))>=3 and len({frozenset(sq(h)) for h in p})==4
  if all(rk(sq(a)^sq(b),d)>=[9,26] for a in p[:2] for b in p[2:]):good.append(n)
 assert rank(good)==3
 print(g,good)
