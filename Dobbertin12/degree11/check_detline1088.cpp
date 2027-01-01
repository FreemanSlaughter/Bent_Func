// Varying lines at weight 1088. Read the output of check_detproducts.cpp.
#include<bits/stdc++.h>
using namespace std;
int m(int i){return 64-(64>>i);}
struct R{
 int i,k,p,n,T;
 int m0()const{return m(i);}
 int a()const{return 64-n-p;}
 int b()const{return 64-T+n-p;}
 string str()const{return to_string(i)+to_string(k)+"."+to_string(p)+"."+to_string(n);}
 int code()const{return 10*i+k;}
};
bool tri(int a,int b,int c,int n=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*n;}
bool ok(R a,R b,R c){
 if(!tri(a.i,b.i,c.i)||!tri(a.p,b.p,c.p,128-a.T)||!tri(a.n,b.n,c.n,a.T)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;
 for(int i:{0,3,5,6}){
   int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
   int u[]={i&1?a.b():a.a(),i&2?b.b():b.a(),i&4?c.b():c.a()};
   for(int j=0;j<3;j++){
     int x=(j+1)%3,y=(j+2)%3;
     if(v[x]+v[y]==v[j]&&u[x]&&u[y]&&u[x]*u[y]!=64*u[j])return false;
   }
 }
 for(int i:{1,2,4,7}){
   if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==3){
    int prod=(i&1?a.b():a.a())*(i&2?b.b():b.a())*(i&4?c.b():c.a());
    if(prod && (a.T==64||prod>0))return false;
   }
 }
 return true;
}
vector<R> V[2];
int off,z,n0,n1;int cnt[10];bool C[100][100][100];
int J0,J1,h,tot;

R a[8];int x[8],s[8],h0[8];
int sqwt[34][34][34];
struct Top{
 int wt=99;
 bool allvol=true,nozero=true;
 set<array<int,4>> vanish;
};
Top tt[34][34][34];
void gt(){
 int i,j,k,d,e,w;
 int cnt=0;while(cin>>i){
  if(i==-2)break;
  cnt++;if(i<0){
   cin>>i>>j>>k;array<int,4> v;for(int &l:v)cin>>l;
   tt[i][j][k].vanish.insert(v);
  }else{
   cin>>j>>k>>e>>d>>w;
   Top &r=tt[i][j][k];r.wt=min(r.wt,w);r.allvol&=e;r.nozero&=!e;
  }
 }
 assert(cnt==535 && i==-2);
 cnt=0;
 while(cin>>i>>j>>k>>w){sqwt[i][j][k]=sqwt[j][i][k]=w;cnt++;}
 assert(cnt==248);
}
Top &top(int i,int j){
 int v[]={a[i].code(),a[j].code(),a[i^j].code()};sort(v,v+3);
 return tt[v[0]][v[1]][v[2]];
}
int rad(int k){
 int i=(k==1?2:1),j=4;
 int best=0;
 for(int y:{i,i^k})for(int r:{j,j^k}){
   auto &p=top(y,r);
   if(!a[k].i)best=max(best,14*p.wt);
   else if(!a[k].k&&p.nozero)best=max(best,28);
   else if(a[k].i==1&&p.wt>=14)best=max(best,p.wt==16?84:56);
 }
 return best;
}

// Convex frequency estimates, weights scaled by 32.
int corr(int s,int m,bool b){
 int v=0;
 for(int i=0;i<=32;i++){
  int need=(1024*s+i*i*m);
  long long num=16384LL*need;
  long long up=sqrt((double)num);while(up*up<num)++up;assert(up*up>=num);
  int t=32-i;
  int g=18*s*1024+9*i*32*m-32*up;
  if(!b)g+=(9*t*32-4*t*t)*m-5*1024*m;
  v=max(v,g);
 }
 return v/1024;
}
int gain(R u){
 int prior=0,r[2]={};
 for(int b=1;b<8;b++){
  int t=corr(s[b],0,b&1);prior+=t;
  r[b&1]=max(r[b&1],corr(s[b],(b&1)?u.n:n1-u.n,b&1)-t);
 }
 return prior+r[0]+r[1];
}

int chargeJ(){
 int nz=0,L=0;
 bool one=false,q=false;
 for(int i=1;i<=7;i++){nz+=a[i].i>0;L+=a[i].m0();one|=a[i].i==1;q|=!a[i].k;}
 h=nz==7?3:nz==6?2:nz==4?1:0;
 if(nz!=0&&nz!=4&&nz!=6&&nz!=7)return 9999;
 J0=off?0:max(448,L*7/2);J1=off?1792:896;
 if(!off){
  for(int i=1;i<=7;i++)for(int j=i+1;j<=7;j++){
   int v[]={a[i].code(),a[j].code(),a[i^j].code()};sort(v,v+3);
   if(v[0]==12&&v[1]==13&&v[2]==13)J0=max(J0,28*29);
   if((v[0]==12&&v[1]==13&&v[2]==23)||(v[0]==13&&v[1]==13&&v[2]==22))J0=max(J0,28*31);
   if(a[i].code()==13||a[j].code()==13)J0=max(J0,28*24);
  }

  if(one)J0=max(J0,616);
  if(q)J0=max(J0,840);
  for(int i=1;i<=7;i++)for(int j=i+1;j<=7;j++)if(a[i].i==1&&a[j].i==1&&a[i^j].i==1)J0=max(J0,784);
 }
 for(int k=off?2:1;k<=(off?3:1);k++){
  int prev=J1+7*a[k].m0();J1=prev;
  if(a[k].i==0)J1+=h<=1?224:(one||q)?112:0;
  if(a[k].i==1&&h<=2)J1+=a[k].k==3?112:84;
  if(!a[k].k&&h<=2)J1+=28;
  J1=max(J1,prev+rad(k));
 }
 return J0+J1;
}
int N;
namespace G{
struct R{
 int i,k,u,n;
 int tr()const{return i+k==4?i%2:min(i,k)==1?0:-1;}
 int m()const{return 256-(256>>i);}
 int bias(bool a=false)const{return a?n-u-16:256-u-n;}
 string str()const{return to_string(i)+to_string(k)+"."+to_string(u)+"."+to_string(n);}
};
bool tri(int a,int b,int c,int t=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*t;}
bool ok(R a,R b,R c){
 if(!tri(a.i,b.i,c.i)||!tri(a.u,b.u,c.u,240)||!tri(a.n,b.n,c.n,272)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;

 for(int i:{0,3,5,6}){
   int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
   int b0[]={a.bias(i&1),b.bias(i&2),c.bias(i&4)};
   for(int j=0;j<3;j++){
     int x=(j+1)%3,y=(j+2)%3;
     if(v[x]+v[y]==v[j]&&b0[x]&&b0[y]&&b0[x]*b0[y]!=256*b0[j])return false;
   }
 }
 for(int i:{1,2,4,7})
 if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==4&&a.bias(i&1)*b.bias(i&2)*c.bias(i&4)*(256-272)<0)return 0;
 return 1;
}
vector<R> A;int N;bool C[150][150][150];
// Parallel planes. Cache feasible profiles by the ordered triple of projections.
struct Candidate{int p,d,wtbase;array<int,4>w,pp;};
struct Plane{
  int l[4],s[4],h[4],ww[4],maxp=-1;
  vector<Candidate> a;

  void rec(int t,int sum){
    if(t<4){
      for(int z=0;z<N;z++){
        auto w=A[z]; int b=t?w.n:272-w.n;
        if(abs(s[t]-b)>maxp||b+sum-272>2*maxp)continue;
        bool can=true;for(int j=0;j<t;j++)if(!C[l[t^j]][z][ww[j]]){can=false;break;}
        if(!can)continue;
        ww[t]=z;
        rec(t+1,b+sum);
      }
      return;
    }
    if(sum%2||sum<272)return;
    int p=(sum-272)/2;
    int d=0,mm=0;
    Candidate c;
    for(int i=0;i<4;i++){
     auto b=A[ww[i]];
     int e=s[i]+p-(i==0?272-b.n:b.n);if(e%2||e<0||e>2*min(s[i],p))return;
     d+=b.u-(i?A[l[i]].u:0);
     mm+=b.m(); c.w[i]=ww[i];c.pp[i]=e/2;
    }
    if(d%4||d<0)return;
    for(int i=0;i<4;i++){
     int a=d/4;
     if(i)for(int j=0;j<4;j++)if(j&&i!=j)a-=(A[ww[j]].u-A[l[j]].u)/2;
     if(a<0||a>h[i])return;
    }
    c.p=p;c.d=d/4;c.wtbase=mm;
    if(p+d/4<=maxp){for(auto b:a)if(b.p<=p&&b.d<=d/4&&b.wtbase<=mm)return; a.push_back(c);}
  }
  void setup(int i,int j,int k,int q){
    if(q<=maxp)return;
    l[1]=i;l[2]=j;l[3]=k;maxp=q;
    int su=0,sv=0;
    for(int r=1;r<4;r++)su+=A[l[r]].u,sv+=A[l[r]].n;
    s[0]=272-sv/2;h[0]=240-su/2;
    for(int r=1;r<4;r++)s[r]=sv/2-A[l[r]].n,h[r]=su/2-A[l[r]].u;
    a.clear();
    rec(0,0);
    sort(a.begin(),a.end(),[](const Candidate& a,const Candidate& b){return a.p<b.p;});
  }
};
map<array<int,3>,Plane>planes;
void setup(){
 for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
 if(i+k==4&&a*b>0)continue;

 int w=256+a*(256>>i),u=(w-16+b*(256>>k))/2,v=w-u;
 if(u>=0&&v>=0&&u<=240&&v<=272)A.push_back({i,k,u,v});
 }
 N=A.size();assert(N<=150); for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(A[i],A[j],A[k]);
}
int idx(int i,int k,int u,int n){
 for(int j=0;j<N;j++)if(A[j].i==i&&A[j].k==k&&A[j].u==u&&A[j].n==n)return j;
 return -1;
}
int add(int i,int j,int k,int J,int margin,int par,int Fadd){
 if(min({i,j,k})<0||!C[i][j][k])return 100000;
 array<int,3> key={i,j,k};sort(key.begin(),key.end());
 auto &P=planes[key];P.setup(key[0],key[1],key[2],margin/6);
 int lo=100000;
 for(auto r:P.a)lo=min(lo,max(Fadd,max(par,6*r.p)+6*r.d)+max(0,(7*r.wtbase-2*J)*3/14));
 return lo;
}
}

// On the affine half retain the four types for the shared paired coefficient.
struct Pair{
 int l[4],b[4],g[4],v[4];int cap=-1;
 struct E{int p,d,m;array<int,4> codes;};vector<E> cand;
 void solve(int i,int sum){
  if(i==4){
   int p=(sum-n0)/2;
   if(p<0||p>cap)return;
   int d=0,M=0;
   array<int,4> cc;
   for(int j=0;j<4;j++){
    R w=V[z][v[j]];
    int e=p+b[j]-(j?w.n:n0-w.n);
    if(e<0||e>2*min(b[j],p))return;
    d+=w.p-(j?V[z][l[j]].p:0); M+=w.m0();
    cc[j]=w.code();
   }
   if(d%4||d<0)return;
   d/=4;
   for(int j=0;j<4;j++){
    int r=d;if(j)for(int k=1;k<4;k++)if(k!=j)r-=(V[z][v[k]].p-V[z][l[k]].p)/2;
    if(r<0||r>g[j])return;
   }
   cand.push_back({p,d,M,cc});return;
  }
  for(int j=0;j<N;j++){
   int m=i?V[z][j].n:n0-V[z][j].n;
   if(abs(m-b[i])>cap||sum+m>n0+2*cap)continue;
   bool t=true;for(int k=0;k<i;k++)if(!C[l[k^i]][j][v[k]]){t=false;break;}
   if(t)v[i]=j,solve(i+1,sum+m);
  }
 }
 void init(int i,int j,int k,int c){
  if(cap>=c)return;
  cap=c;
  l[1]=i;l[2]=j;l[3]=k;
  int p=(aX(i).p+aX(j).p+aX(k).p)/2,q=(aX(i).n+aX(j).n+aX(k).n)/2;
  for(int t=0;t<4;t++)b[t]=t?q-aX(l[t]).n:n0-q,g[t]=t?p-aX(l[t]).p:128-n0-p;
  cand.clear();solve(0,0);
 }
 R aX(int i){return V[z][i];}
};
map<array<int,4>,Pair> table7;
int local(int bb,int cc,int J,int margin,int extra0,bool clean){
 int i=x[bb],j=x[cc],k=x[bb^cc];
 auto &P=table7[{z,i,j,k}];P.init(i,j,k,margin/12);
 int best=9999;
 for(auto &w:P.cand){
  int f=extra0;
  if(clean && bb>=2 && cc>=2){
   auto &d=top(bb,cc);auto co=w.codes;sort(co.begin(),co.end());
   int v=d.vanish.count(co)?0:8;
   if(co[0]==3||co[3]==30){
    int u=w.codes[0];if(u==3||u==30)v=d.wt;
   }
   f=max(f,min(144,12*v+(d.nozero?4:0)));
   if(d.allvol&&w.p<2)continue;
   int u0=w.codes[0],e0=w.codes[3],e1=w.codes[2],e2=w.codes[1];
   auto rev=[](int i){return i%10*10+i/10;};
   int e3=rev(u0),r1=a[bb].code(),r2=a[cc].code(),r3=a[bb^cc].code();
   int b1=sqwt[e0][e1][r1],b2=sqwt[e0][e2][r2],b3=sqwt[e1][e2][r3];
   int h1=sqwt[e3][e2][rev(r1)],h2=sqwt[e3][e1][rev(r2)],h3=sqwt[e3][e0][rev(r3)];
   f=max(f,6*max({b1+h1,b2+h2,b3+h3}));
   if(!off&&!a[1].i){
    int adj=14*d.wt+6*max(0,b1+b2+b3-2*d.wt);
    adj=max(adj,14*d.wt+12*max(0,max({b1,b2,b3})-d.wt));
    f+=max(0,896+min(448,adj)+J0-J1-J);
   }
  }
  int Fadd=6*(w.d+max(0,w.d-P.g[0]+h0[0]))+12*w.p;
  if(h0[0]==128-n0) Fadd+=16*(n0==64?4:2);
  int Jadd=0;
  if(!off){
   int lm=(a[bb].m0()+a[cc].m0()+a[bb^cc].m0())/2;
   Jadd=max(0,6*(w.m/2+lm-J/7));
  }
  best=min(best,Fadd+Jadd+f);
 }
 return best;
}

int par(R u){
 int l=6*min(u.n,n1-u.n);
 for(auto w:V[1-z])if(!w.i&&w.n+w.p==64)
 for(auto t:V[1-z])if(t.code()==u.code()&&ok(w,u,t))l=min(l,6*(t.n+24));
 return l;
}
int extra(R u){
 if((!u.k&&u.n==n1&&!u.p&&h<=2)||(!u.i&&!u.n&&!u.p&&(h<=1||!a[2].k||!a[4].k||!a[6].k)))return 100;
 return 0;
}
int single(int i,int k,R u,int f,int J){
 int w=a[1].i;
 if(!off&&i>w){
  int L=0;
  for(int l=1;l<8;l++)L+=a[l].m0();
  int jmin=9999;
  for(int c:{m(w),64,128-m(w)})for(int d:{m(w),64,128-m(w)}){
   if(c+d<2*m(i))continue;
   int jz=max({J0,14*c,7*(L+c-m(w))/2});
   jmin=min(jmin,jz+max(J1,896+7*d));
  }
  J=max(J,jmin);
 }
 if(J+f>3264)return 9999;
 int pr=6*min(u.n,n1-u.n);
 int ad=extra(u);
 int Fj=J-J1,ma=3264-J-f;
 int pa=0;
 if(ma>=max(pr,ad)){
  for(int y=1;y<=6;y++)for(int l=y+1;l<=7;l++)if((y^l)>l){
   pa=max(pa,local(y,l,Fj,ma-max(pr,ad),max(pr,ad),!u.p&&(!u.n||u.n==n1)));
   if(pa>ma)break;
  }
 }else pa=9999;
 int pa2=6*n0+max(pr,ad);
 for(auto w:V[1-z])if(!w.i&&w.n+w.p==64)
 for(auto t:V[1-z])if(t.code()==u.code()&&ok(w,u,t))pa2=min(pa2,6*24+max(6*t.n,ad));
 return J+min(pa,pa2);
}
// Iterate the paired radical counts and both global half-ranks.
int first(int payF){
 int best=10000;
 for(R u:V[1-z])if(u.code()==a[1].code()){
  int f=payF+7*u.p+5*(n1-u.n)+gain(u);
  int pr=par(u),ad=extra(u);
  if(f+J0+J1+max(pr,ad)>3264)continue;
  for(int i=a[1].i;i<=a[1].i+1;i++)for(int k=a[1].k;k<=a[1].k+1;k++){
   int r=G::idx(i,k,2*(a[1].p+u.p),2*(a[1].n+u.n));
   if(r<0||(i==4&&!G::A[r].bias())||(k==4&&!G::A[r].bias(1)))continue;
   int J=J0+J1;
   if(!off && a[1].code()==30 && i==4 && k==0 && !a[2].i){
    int b=9999;
    for(int c:{56,64,72})for(int d:{56,64,72})if(c+d>=120){
     int v=max(0,(a[4].m0()+a[5].m0()-c)/2);
     int need=max({2+v,12,10+v/2});
     b=min(b,896+14*c+7*d+14*need);
    }
    J=max(J,b);
   }
   if(!off&&h<=1&&!a[1].i){
    int v=max(a[2].code(),a[4].code());
    static const map<int,int> hyp={{3,16},{12,22},{13,30},{21,24},{22,30},{23,38},{30,30},{31,30},{32,36},{33,42}};
    int b=min(28*59+J0/2,28*55+14*hyp.at(v));
    J=max(J,min({b,28*(36+40),J0+1344}));
   }
   if(!off && !k && i==4 && a[1].code()==30){
    int b=9999;
    for(int c:{56,64,72})for(int d:{56,64,72})if(c+d==120||c+d==136){
     int t=c;
     for(int v:{2,4,6}){
      t+=a[v].m0()+a[v+1].m0();
      if(c==64 && a[v].i+a[v].k==3)t+=64-max(a[v].m0(),a[v+1].m0());
     }
     int bound=max(J1,896+7*d+28*int(top(2,4).nozero));
     if(d==64 && a[2].i+a[2].k==3 && a[4].i+a[4].k==3 && top(2,4).nozero)
       bound=max(bound,896+7*d+56);
     b=min(b,max({J0,7*t/2,14*c+28*(c==64?4:2)})+bound);
    }
    J=max(J,b);
   }
   if(off && !k && i==4 && a[1].code()==30 && !a[2].i){
    int g=top(1,4).wt;
    int t=min(g+6,min(18,g+(a[4].m0()+a[5].m0()-56)/4));
    if(a[4].i+a[4].k!=3)t=min(t,14);
    J=max(J,min(1792+448+392,1792+392+14*t));
   }
   // Mixed coefficient of the globally completed J discrepancy.
   if(off && a[2].i==0){
    if(!a[1].i && !i)J=max(J,1792+14*46);
    if(a[1].code()==12&&a[4].code()==21&&a[5].code()==30
       &&a[1].p+a[1].n!=64&&u.p+u.n!=64)
      J=max(J,1792+7*32+14*18);
   }
   if(off && h==3 && a[2].code()==12 && i==4 && !k &&
       (a[6].i+a[6].k==3 || a[4].i+a[4].k==3)){
    auto &r0=top(2,4);
    bool mixed=(abs(a[4].i-a[6].i)!=1||a[4].i+a[4].k!=a[6].i+a[6].k);
    int lo=r0.nozero?10:(mixed?8:4);
    J=max(J,2352+14*min(8,lo));
   }
   vector<pair<int,int>> ps;
   for(int v=2;v<=(off?2:6);v+=2){
    auto p=[&](R b){return G::idx(b.i+1,b.k+1,2*b.p+128-n1,2*b.n+n1);};
    int y=p(a[v]),z=p(a[v+1]);
    if(min(y,z)<0||!G::C[r][y][z]){J=5000;break;}
    ps.push_back({y,z});
    J=max(J,7*((off?256:G::A[r].m())+G::A[y].m()+G::A[z].m())/2);
   }
   if(f+J+max(pr,ad)>3264)continue;
   int cost=0;
   for(auto [y,z]:ps)cost=max(cost,G::add(r,y,z,J,3264-f-J,pr,ad));
   if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));
  }
 }
 return best;
}

int base(){
 R t=a[1];int val=99999;
 for(R u:V[1-z])if(u.code()==t.code()){
 val=min(val,7*u.p+5*(n1-u.n)+max(par(u),extra(u)));
 }
 return val;
}
void test(int p,int b){
 if(p%4||b%4)return;
 for(int j=1;j<8;j++){
  int l=-p,r=-b;
  for(int k=1;k<=7;k++)if(__builtin_parity(j&k))l+=2*a[k].p,r+=2*a[k].n;
  if(l<0||r<0||l%4||r%4)return;
  s[j]=r/4;h0[j]=l/4;
 }
 s[0]=n0-b/4;h0[0]=128-n0-p/4;
 if(s[0]<0||h0[0]<0)return;
 int f=14*(p/4+s[0]);
 if(tot+f>3264)return;
 int finalprice=first(f+7*(128-n1));if(finalprice>3264)return;
 cnt[3]++;
 cout<<off<<" "<<n0<<" "<<finalprice<<" "<<h;
 for(int i=1;i<=7;i++)cout<<" "<<a[i].str();
 cout<<"\n";
}
int bound[8];
void rec(int i,int p,int b){
 if(i==8){test(p,b);return;}
 int code=a[i].code();
 for(int t=0;t<N;t++){
  R u=V[z][t];
  if(u.code()!=code)continue;
  if(2*tot+28*n0+7*(p-b+u.p-u.n+bound[i])>6528)continue;
  bool bad=false;
  for(int j=1;j<i;j++)if((i^j)<j&&!C[t][x[j]][x[j^i]])bad=true;
  if(bad)continue;
  x[i]=t;a[i]=u;
  rec(i+1,p+u.p,b+u.n);
 }
}
vector<R> types;
int mins[40];
bool canon(){
 for(int b=2;b<=(off?3:7);b++)for(int c=2;c<=7;c++)if((b^c)>=2){
  int l[]={1,b,b^1,c,c^1,c^b,c^b^1};
  for(int i=1;i<=7;i++){
   if(a[l[i-1]].code()<a[i].code())return false;
   if(a[l[i-1]].code()>a[i].code())break;
  }
 }
 return true;
}
void rankrec(int i){
 if(i==8){
  if(!canon())return;
  int t=chargeJ()+7*(128-n1);
  if(t>3264)return;
  tot=t+base();
  int d=0;
  for(int j=7;j;j--){bound[j]=d;d+=mins[a[j].code()];}
  if(2*tot+28*n0+7*d>6528)return;
  cnt[0]++;
  rec(1,0,0);return;
 }
 for(R r:types){
  bool bad=false;
  for(int j=1;j<i;j++)if((i^j)<j){
   auto b=a[j],c=a[j^i];
   if(!tri(r.i,b.i,c.i)||!tri(r.i,b.k,c.k)||!tri(b.i,c.k,r.k)||!tri(c.i,r.k,b.k))bad=true;
  }
  if(bad)continue;
  a[i]=r;rankrec(i+1);
 }
}
int main(){
 gt();G::setup();
 for(int i=0;i<=3;i++)for(int k=3-i;k<=3;k++){
  types.push_back({i,k,0,0,0});
  for(int T:{64,72})for(int e:{-1,0,1})for(int f:{-1,0,1}){
   if(i+k==3&&e*f&&(T==64||e*f>0))continue;
   int p=(128-T-e*(64>>i)-f*(64>>k))/2,q=64-e*(64>>i)-p;
   if(p>=0&&q>=0&&p<=128-T&&q<=T)V[T==72].push_back({i,k,p,q,T});
  }
 }
 for(z=0;z<2;z++){
  n0=64+z*8;n1=136-n0; N=V[z].size();
  fill(mins,mins+40,999);
  for(R r:V[z])mins[r.code()]=min(mins[r.code()],r.p-r.n);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(V[z][i],V[z][j],V[z][k]);
  for(off=0;off<=1;off++){fill(cnt,cnt+10,0);rankrec(1);cerr<<z<<" "<<off<<" "<<cnt[0]<<" "<<cnt[3]<<endl;}
 }
}
