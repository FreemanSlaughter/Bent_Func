"""W types 03 and 30 with J missing zero, and W type 30 in span three. Read check_detproducts.cpp output on stdin."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
src = (root/"check_detline1088.cpp").read_text()
def change(a,b):
    global src
    assert src.count(a)==1
    src=src.replace(a,b)

extra=r'''
int third[34],tails,hit,hitcases;
// The surviving W=30 data fix M_w=T. Transport the polar S of the uv
// correction through the two J classes, using their own matrix origin.
void line_test(int J,int F){
 int i=x[2],j=x[4],k=x[6];
 int cap=3264-J-F;
 assert(cap>=0&&cap<288); if(off)assert(h0[0]>=24);
 auto &plane=table7[{z,i,j,k}];plane.init(i,j,k,cap/12);
 int j0=1792+7*(a[2].m0()+a[3].m0());
 if(off)assert(J>=j0&&(J-j0)%14==0);
 for(auto &w:plane.cand){
   // Transfer to F, t=1, as in local(). No truncation since K=1.
   auto &d=top(2,4);auto co=w.codes;sort(co.begin(),co.end());
   int v=d.vanish.count(co)?0:8;
   if(w.codes[0]==3||w.codes[0]==30)v=d.wt;
   int f=12*v+(d.nozero?4:0);
   if(d.allvol&&w.p<2)continue;
   int u0=w.codes[0],e0=w.codes[3],e1=w.codes[2],e2=w.codes[1];
   auto rev=[](int i){return i%10*10+i/10;};
   int e3=rev(u0),r1=a[2].code(),r2=a[4].code(),r3=a[6].code();
   int b1=sqwt[e0][e1][r1],b2=sqwt[e0][e2][r2],b3=sqwt[e1][e2][r3];
   int h1=sqwt[e3][e2][rev(r1)],h2=sqwt[e3][e1][rev(r2)],h3=sqwt[e3][e0][rev(r3)];
   f=max(f,6*max({b1+h1,b2+h2,b3+h3}));
   int t0=12*(w.p+w.d);
   if(!off){
     if(t0+f>cap)continue;
     assert(e0==3&&w.d==0&&(u0==21||u0==22));
     hitcases++;
     int corr=gain({3,0,0,n1,n1});
     if(u0==21){
      assert(corr==31);
      assert(t0+2*(9*n1-128*3)/3>cap+corr);
     }else{
      assert(!corr&&v==8&&14*(w.p+v)>cap);
     }
     cout<<"span3 "<<n0<<" S "<<e0<<" sum "<<u0<<" p "<<w.p
         <<" E floor "<<v<<" cap "<<cap<<" gain "<<corr<<endl;
     continue;
   }
   // J radical differences using the four types S,S+P,S+R,S+P+R.
   int q0=(m(e0/10)+m(e1/10)-a[2].m0())/2;
   int q1=(m(e2/10)+m(u0%10)-a[3].m0())/2;
   int jat=max(0,6*(min(q0+q1,56)-(J-j0)/14));
   if(f+t0+jat<=cap){
    assert(e0==3 && w.p==0 && w.d==0);
    cout<<"tail "<<n0<<" P "<<r1<<" R "<<r2<<" F "<<F<<" J "<<J
        <<" cap "<<cap<<" q0 "<<q0<<" q1 "<<q1<<endl;
    tails++;
   }
 }
}
'''
change('int local(',extra+'int local(')
change('if(!canon())return;','if((!off&&a[1].code()!=30)||!canon())return;')
change('if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));',r'''
if(f+J+cost<=3264){
 int b=f+max(J+cost,single(i,k,u,f,J));best=min(best,b);
 if(b<=3264){
  int w=a[1].code();
  if(!off){
    if(h==3){
     assert(w==30&&!a[1].p&&a[1].n==n0&&!u.p&&u.n==n1&&i==4&&k==0);
     hit++;line_test(J,f);
    }
    continue;
  }
  third[w]++;
  assert(w==30||w==21||w==3);
  if(w==3)assert(!a[1].p&&!a[1].n&&u.p+u.n==128&&i==1);
  if(w==30){
   assert(!a[1].p&&a[1].n==n0&&!u.p&&u.n==n1&&i==4&&k==0);
   line_test(J,f);
  }
 }
}''')
change('cout<<off<<" "<<n0<<" "<<finalprice<<" "<<h;', 'return;')
src=src.rstrip()[:-1]+'''
 cout<<"Offset 0 span-three extensions "<<hit<<" mixed cases "<<hitcases<<endl;
 assert(hit==7&&hitcases==7);
 cout<<"Offset 1 extensions by W: 03 "<<third[3]<<", 21 "<<third[21]<<", 30 "<<third[30]<<"; tails "<<tails<<endl;
 assert(third[3]==1&&third[21]==9&&third[30]==19&&tails==6);
}
'''
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/"line"
    run(['g++','-O3','-march=native','-std=c++17','-x','c++','-','-o',str(exe)],
        input=src,text=True,check=True)
    run([str(exe)],check=True)
