"""Offset zero, type 03 and planes 13/30/31 and 22/22/30. Read product tables."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys
from itertools import combinations
from collections import Counter

# Check the Gram bound when a type 22 form involves z.
parts=Path(__file__).with_name('check_detproducts.cpp').read_text().split('int main(){')[0]+r'''
int main(){
 init(); int n=0;
 for(int p=1<<15;p<N;p++) if(code[p]==22){
   assert(gram(C^mul(Q,p))>=14);
   n++;
 }
 cout<<"Type 22 involving z, checked "<<n<<" forms"<<endl;
 assert(n>0);
}
'''
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/'form'
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-x','c++','-','-o',str(exe)],input=parts,text=True,check=True)
    subprocess.run([str(exe)],check=True)

src=Path(__file__).with_name("check_detline1088.cpp").read_text()
src=src.replace('int first(int payF){','int calls=0;\nint first(int payF){')
stmt='if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));'
assert src.count(stmt)==1
src=src.replace(stmt,r'''
   if(f+J+cost<=3264){
    int v=f+max(J+cost,single(i,k,u,f,J));
    best=min(best,v);
    if(v<=3264){
     assert(!a[1].p&&!a[1].n&&!u.n&&!u.p);
     assert(n0==72 || a[2].code()==13);
     assert((a[2].code()==13&&a[4].code()==30&&a[4].n==n0&&!a[4].p)
         || (a[2].code()==22&&a[4].code()==22&&a[6].n==n0&&!a[6].p));
     assert(J==2128&&3264-J-f<=200);
     assert(!s[0]); if(a[2].i==2)assert(gain(u)==0); else if(n0==72)assert(a[2].n==24&&a[2].p==8);else assert(3264-f-J==187);
     checkmode=true;
     int lo=local(2,4,J-J1,3264-f-J-extra(u),extra(u),true);
     assert(lo<=3264-f-J);
     checkmode=false;
     calls++;
     cout<<"03 h2 "<<n0<<" "<<a[2].str()<<" "<<a[4].str()<<" "<<a[6].str()
         <<" f "<<f<<" J "<<J<<" room "<<3264-f-J<<endl;
    }
   }
''')
src=src.replace('if(!canon())return;', 'if(off||a[1].code()!=3||!canon())return;')
src=src.replace('int t=chargeJ()+7*(128-n1);','int t=chargeJ()+7*(128-n1);if(h!=2||(a[2].code()!=13&&a[2].code()!=22))return;')
src=src[:src.index(' cout<<off<<" "<<n0<<" "<<finalprice')]+'''\n}\n''' + src[src.index('int bound[8];'):]
src=src.replace('cerr<<z<<" "<<off<<" "<<cnt[0]<<" "<<cnt[3]<<endl;', '')
src=src.rstrip()[:-1]+'''assert(calls==3);\n}\n'''
src=src.replace('int local(', 'bool checkmode=false;\nint local(')
src=src.replace('  best=min(best,Fadd+Jadd+f);','''  if(checkmode && Fadd+Jadd+f<=margin+extra0)assert(w.codes[0]==30);
  best=min(best,Fadd+Jadd+f);''')
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/'tail'
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-x','c++','-','-o',str(exe)],input=src,text=True,check=True)
    subprocess.run([str(exe)],stdin=sys.stdin,check=True)
