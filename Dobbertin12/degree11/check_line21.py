"""Type 21. Read the output of check_detproducts on stdin."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
root=Path(__file__).resolve().parent
tables=sys.stdin.read()
def build(path, src, data):
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-x','c++','-','-o',str(path)],input=src,text=True,check=True)
    subprocess.run([str(path)],input=data,text=True,check=True)

# Keep the prior enumeration, including all global rank and sign choices.
src=(root/'check_detline1088.cpp').read_text()
src=src.replace('int first(int payF){','int extensions[2]={};\nint first(int payF){')
stmt='if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));'
assert src.count(stmt)==1
src=src.replace(stmt,r'''
   if(f+J+cost<=3264){
    int v=f+max(J+cost,single(i,k,u,f,J));
    best=min(best,v);
    if(v<=3264){
      int room=3264-f-J;
      assert(a[2].p==0&&a[2].n==0);
      assert(u.n>n1/2 && n1-u.n+u.p==32);
      int residual=room-6*(n1-u.n);
      assert(residual<=24 && room<=144);
      assert(6*n0>room && 6*u.n>room);
      for(auto r:V[z])if(r.n)assert(12*r.n>24);
      for(auto r:V[1-z])if(r.code()==21)assert(r.n>0);
      int r=a[4].code(),s=a[5].code();
      if(s<r)swap(s,r);
      assert((r==3&&s==21)||(r==12&&(s==30||s==31))||
             (r==21&&s==22)||(r==22&&s==31));
      extensions[off]++;
    }
   }
''')
src=src.replace('if(!canon())return;', 'if(a[1].code()!=21||!canon())return;')
src=src[:src.index(' cout<<off<<" "<<n0<<" "<<finalprice')]+'''\n}\n''' + src[src.index('int bound[8];'):]
src=src.replace('cerr<<z<<" "<<off<<" "<<cnt[0]<<" "<<cnt[3]<<endl;', 'cout<<"Type 21, offset "<<off<<", active "<<n0<<", rows "<<cnt[3]<<endl;')
src=src.rstrip()[:-1]+'''
 cout<<"Type 21, extensions "<<extensions[0]<<"+"<<extensions[1]<<endl;
 assert(extensions[0]==2&&extensions[1]==9);
}
'''
with TemporaryDirectory() as t: build(Path(t)/"w21",src,tables)
