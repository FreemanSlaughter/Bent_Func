"""The nine offset-zero type-03 profiles with a 12 or 21 projection, span two.
Reads the output of check_detproducts.cpp on stdin. See line03.md."""
from pathlib import Path
from math import isqrt
from tempfile import TemporaryDirectory
import subprocess
import sys

root = Path(__file__).resolve().parent
source = (root/'check_detline1088.cpp').read_text()
def replace(old, new):
    global source
    assert source.count(old)==1, old
    source = source.replace(old, new)
# Replay the previously listed rows under the old comparison. Record every
# locally affordable mixed choice, without selecting a minimizer.
replace('while(cin>>i>>j>>k>>w)', 'while(cnt<248&&cin>>i>>j>>k>>w)')
replace('int local(int bb', 'bool record=false; int allowance; int local(int bb')
replace('best=min(best,Fadd+Jadd+f);', '''if(record && Fadd+Jadd+f<=margin+extra0){
 cout<<n0<<" "<<a[2].str()<<" "<<a[4].str()<<" "<<a[6].str()<<" ";
 for(int c:w.codes)cout<<c<<" ";
 cout<<w.p<<" "<<w.d<<" "<<Jadd<<" "<<allowance-Fadd-Jadd<<" "<<s[0]<<endl;
 }
 best=min(best,Fadd+Jadd+f);''')
replace('if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));', '''if(f+J+cost<=3264){
   int v=f+max(J+cost,single(i,k,u,f,J));
   best=min(best,v);
   if(v<=3264){
    assert(!u.p&&!u.n&&i==0&&k==4&&J==J0+J1);
    int ma=3264-J-f;
    assert(ma<6*24+6*(n1==64?28:32));
    record=true; allowance=ma+gain(u);
    assert(local(2,4,J0,ma-max(pr,ad),max(pr,ad),true)<=ma);
    record=false;
   }
  }''')
source=source.split('void test(int p,int b)')[0]+'vector<R> types;\nint main(){'+source.split('int main(){')[1].split(' for(z=0;z<2;z++){')[0]+r'''
 int oldh,pr;
 while(cin>>off>>n0>>pr>>oldh){
  z=n0==72;n1=136-n0; N=V[z].size();
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(V[z][i],V[z][j],V[z][k]);
  int p=0,b=0;
  for(int i=1;i<=7;i++){
   string str;cin>>str;x[i]=-1;
   for(int j=0;j<N;j++)if(V[z][j].str()==str)x[i]=j;
   assert(x[i]>=0);a[i]=V[z][x[i]];p+=a[i].p;b+=a[i].n;
  }
  for(int j=1;j<8;j++){
   int l=-p,r=-b;
   for(int k=1;k<=7;k++)if(__builtin_parity(j&k))l+=2*a[k].p,r+=2*a[k].n;
   s[j]=r/4;h0[j]=l/4;
  }
  s[0]=n0-b/4;h0[0]=128-n0-p/4;
  chargeJ();
  assert(h==2&&!off&&!a[1].i&&a[1].p+a[1].n==0);
  assert(J0==7*(a[2].m0()+a[4].m0()+a[6].m0()));
  assert(J1==896+14*top(2,4).wt);
  int f=14*(p/4+s[0]);
  assert(first(f+7*(128-n1))==pr);
 }
}
'''
def selected(t):
    return len(t)==11 and t[0]=='0' and t[1] in ('64','72') and t[3]=='2' and t[4][:2]=='03' and t[5][:2] in ('12','21')
rows=[s for s in (root/'determinant_checks.txt').read_text().splitlines() if selected(s.split())]
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/'repeat'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-x','c++','-','-o',str(exe)],input=source,text=True,check=True)
    data=sys.stdin.read()+'\n'+'\n'.join(rows)+'\n'
    out=subprocess.run([str(exe)],input=data,text=True,capture_output=True,check=True).stdout.splitlines()
print("detailed rows",len(rows),"mixed choices",len(out))
assert len(rows)==len(out)==33
summaries={}
for line,row in zip(out,rows):
    fields=line.split()
    n=int(fields[0]); V,U,W=fields[1:4]
    assert [V,U,W]==row.split()[5::2]
    P,R,X=[int(k[:2]) for k in (V,U,W)]
    H,H1,H2,S,p,d,Y,limit,s0=map(int,fields[4:])
    assert d==0
    key=(P,R,X)
    assert H==(21 if P==R==12 else 30)
    assert Y=={(12,12,22):96,(12,21,31):96,(21,21,21):24,(21,21,22):72}.get(key,0)
    assert S=={(12,12,22):13,(12,21,31):13,(21,21,21):12,(21,21,22):22}.get(key,3)
    summaries.setdefault((n,key),set()).add((s0,limit))
for (n,key),sub in sorted(summaries.items()):print(n,key,sorted(sub))
assert len(summaries)==9

# For the two triples using a z derivative, the results below bound
# inactive full-zero errors and the sign transforms at nonzero frequencies.
ones=(1<<128)-1
aff=[sum(((x&y).bit_count()%2^(y>>7))<<x for x in range(128)) for y in range(256)]
A,B,C=[aff[1<<i]&aff[2<<i] for i in (0,2,4)]
Z=aff[64]
Q=A^B^C

def signature(X,T):
    return f'{(X&~T).bit_count()}.{(X&T).bit_count()}'

def rootup(n):
    return isqrt(n-1)+1 if n else 0

def slope_min(T,V,U,base):
    best=10000
    # The derivative is a function on the first six coordinates.
    for l in (aff[i] for i in range(256) if i&64==0):
        L=base^l
        inv=(L&~(T|V|U)&ones).bit_count()//2
        val=28*inv
        for b in (1,2,3):
            G=T&(V if b&1 else ~V)&(U if b&2 else ~U)
            s=G.bit_count()
            h=(G&L).bit_count()
            assert h%2==s%2==0
            val+=max(0,18*s-rootup(8192*h)-rootup(8192*(s-h)))
        best=min(best,val)
    return best

mins={}
for line in out:
    n,v,u,w,*remainder=line.split()
    n=int(n)
    _,_,_,_,_,_,_,limit,s0=map(int,remainder)
    key=tuple(int(x[:2]) for x in [v,u,w])
    T=Q^ones^(Z if n==64 else 0)
    if key not in ((12,12,21),(12,21,30)):
        continue
    if key==(12,21,30):
        assert w==f'30.0.{n}'
        m={64:{104:'32.32',216:'24.40',328:'16.16'},
           72:{144:'28.36',256:'20.44',368:'12.20'}}
        assert v[3:]==m[n][limit]
    for i,X in enumerate(aff):
        V=A^X
        if signature(V,T)!=v[3:]:continue
        for j,Y in enumerate(aff):
            U=(B if key==(12,12,21) else Q^A)^Y
            if signature(U,T)!=u[3:] or signature(V^U,T)!=w[3:]:continue
            k=(n,key,limit)
            f=0
            if key==(12,12,21):
                if n==64:
                    assert bool(i&64) != bool(j&64)
                else:
                    assert not (i|j)&64
                    f=min(slope_min(T,V,U,A^B),slope_min(T,V,U,C))
                    assert f+56>limit
            elif n==72 and limit!=144:
                assert not (i|j)&64
                f=min(slope_min(T,V,U,0),slope_min(T,V,U,Q))
                assert f+196>limit
            mins[k]=min(mins.get(k,10000),f)
for k,m in sorted(mins.items()):
    if m: print(k,'affine-half gain >=',m)
