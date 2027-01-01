from collections import Counter
import itertools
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
def typ(N):
 if N&64:return 'B'
 if N==0:return '0'
 a=N>>3; b=N&7
 return 'A' if a==0 or b==0 or a==b else 'C'
def charges(d,j,f):
 m=64>>d
 J=max(17 if '0' in j and d>=2 else 16.5 if '0' in j else 18,16-m*j.count('0')/8+m*j.count('C')/8)
 if d<4:
  counts={1:[[12,16]],2:[[4,8,8,8],[6,6,6,10]],3:[[6,4,4,4,4,2,2,2],[4,4,4,4,4,4,4,0]]}
  rows=[]
  for sizes in counts[d]:
   for k in set(itertools.permutations(sizes)):
    n0=sum(v for v,e in zip(k,f) if e=='0')
    nc=sum(v for v,e in zip(k,f) if e=='C')
    rows.append((n0,nc))
 else:
  rows=[(m*f.count('0'),i) for i in range(1+m*f.count('C')) if 0<=m*f.count('C')-i<=36]
 def price(n0,nc):
  qc=m*f.count('C')-nc
  return 7-n0/8+nc/8+3*min(qc,36-qc)/28
 return J,min(price(*kw) for kw in rows)

pairs=set()
for d in range(1,7):
 for b in spaces(6,d):
  s=span(b)
  profiles={''.join(sorted(typ(x^v) for v in s)) for x in range(64) if x==min(x^v for v in s)}
  for j,f in itertools.product(profiles,repeat=2):
   if 'C' not in j+f and '0' in j+f: continue
   pairs.add((d,j,f))
print('Distinct parallel image patterns',len(pairs))
for d,j,f in sorted(pairs):
 J,F=charges(d,j,f)
 if 14*(J+F)<=361.000001:print(d,j,f,J,F)

for d in range(1,7):
 for b in spaces(6,d):
  s=span(b)
  for x in range(64):
   if x!=min(x^v for v in s):continue
   M=[x^u for u in s]
   if not all(typ(y)=='A' for y in M):continue
   L={y>>3 or y&7 for y in M}
   R={bool(y>>3)+2*bool(y&7) for y in M}
   if d==1:continue
   assert d==2
   dirtype=''.join(sorted(typ(y) for y in s))
   assert (len(L),len(R),dirtype) in [(4,1,'0AAA'),(3,3,'0ACC')]
print('All type-A geometry checks passed')
