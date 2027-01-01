"""Offset zero, type 03 and residual polar dimension one. Read product tables."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys
from itertools import combinations
from collections import Counter

# A decomposable four-form has a four-dimensional annihilator on one-forms.
pairs=[(1<<i)|(1<<j) for i,j in combinations(range(6),2)]
def mul(f,g):
    out=set()
    for a in f:
        for b in g:
            if not a&b:
                out.symmetric_difference_update({a|b})
    return out
def rank(rows):
    base={}
    for v in rows:
        while v:
            i=v.bit_length()
            if i not in base:
                base[i]=v
                break
            v^=base[i]
    return len(base)
def hr(f):
    return rank([sum(x^a for x in f if x&a) for a in [1<<i for i in range(6)]])//2
q={3,12,48}
C={15,51,60}
count=Counter()
for m in range(1<<15):
    R={a for j,a in enumerate(pairs) if m>>j&1}
    f=C^mul(q,R)
    assert f
    if rank([sum(1<<x for x in mul(f,{1<<j})) for j in range(6)])<=2:
        count[hr(R),hr(R^q)]+=1
assert count=={(1,2):336,(2,1):336}
print('Weight-four graph errors, half-rank pairs',sorted(count.items()),flush=True)

src=Path(__file__).with_name("check_detline1088.cpp").read_text()
src=src.replace('int first(int payF){','int calls=0;\nint first(int payF){')
stmt='if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));'
assert src.count(stmt)==1
src=src.replace(stmt,r'''
   if(f+J+cost<=3264){
    int v=f+max(J+cost,single(i,k,u,f,J));
    best=min(best,v);
    if(v<=3264){
     assert(!a[1].p&&!a[1].n&&!a[2].i);
     int T=a[4].code(),room=3264-J-f;
     assert(T==30||T==21);
     if(T==21){
       assert(n0==64&&!a[2].n&&!a[2].p&&a[4].p==16&&a[4].n==48);
       assert(!u.n&&!u.p&&room==122);
     }else{
       assert((a[4].n==n0&&!a[4].p)||(a[6].n==n0&&!a[6].p));
       if(a[2].n+a[2].p){
         assert(a[2].n+a[2].p==64&&!u.n&&!u.p);
         assert((a[2].p==28&&room<=160)||(n0==72&&a[2].p==24&&room==200));
       }else if(u.n+u.p==0){
         assert((n0==64&&room==326&&gain(u)==226)||(n0==72&&room==236));
       }else{
         assert(n0==64);
         if(u.n+u.p==128)assert(f==912&&gain(u)==128);
         else assert(u.p==24&&u.n==40&&room==245);
       }
     }
     calls++;
     cout<<"03 h1 "<<n0<<" "<<a[2].str()<<" "<<a[4].str()<<" "<<a[6].str()
         <<" paired "<<u.str()<<" full "<<i<<k<<" f "<<f<<" J "<<J<<" room "<<room<<endl;
    }
   }
''')
src=src.replace('if(!canon())return;', 'if(off||a[1].code()!=3||!canon())return;')
src=src.replace('int t=chargeJ()+7*(128-n1);','int t=chargeJ()+7*(128-n1);if(h!=1)return;')
src=src[:src.index(' cout<<off<<" "<<n0<<" "<<finalprice')]+'''\n}\n''' + src[src.index('int bound[8];'):]
src=src.replace('cerr<<z<<" "<<off<<" "<<cnt[0]<<" "<<cnt[3]<<endl;', '')
src=src.rstrip()[:-1]+'''assert(calls==12);\n}\n'''
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/'one'
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-x','c++','-','-o',str(exe)],input=src,text=True,check=True)
    subprocess.run([str(exe)],stdin=sys.stdin,check=True)
