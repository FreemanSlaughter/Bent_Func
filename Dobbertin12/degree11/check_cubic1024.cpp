// Build e.g. c++ -std=c++17 -O3 check_cubic1024.cpp -o screen
// Run: python3 check_cubic1024.py | ./screen
#include<bits/stdc++.h>
using namespace std;
int T,S;
struct R{
 int i,k,u,n;
 int tr()const{return i+k==4?i%2:min(i,k)==1?0:-1;}
 int m()const{return 128-(128>>i);}
 int bias(bool a=false)const{return a?n-u+128-T:128-u-n;}
 string str()const{return to_string(i)+to_string(k)+"."+to_string(u)+"."+to_string(n);}
};
bool tri(int a,int b,int c,int t=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*t;}
bool ok(R a,R b,R c){
 if(!tri(a.i,b.i,c.i)||!tri(a.u,b.u,c.u,S)||!tri(a.n,b.n,c.n,T)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;
 if(min({a.tr(),b.tr(),c.tr()})>=0&&((a.tr()+b.tr()+c.tr())%2))return 0;
 for(int i:{0,3,5,6}){
   int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
   int b0[]={a.bias(i&1),b.bias(i&2),c.bias(i&4)};
   for(int j=0;j<3;j++){
     int x=(j+1)%3,y=(j+2)%3;
     if(v[x]+v[y]==v[j]&&b0[x]&&b0[y]&&b0[x]*b0[y]!=128*b0[j])return false;
   }
 }
 for(int i:{1,2,4,7})
 if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==4&&a.bias(i&1)*b.bias(i&2)*c.bias(i&4)*(128-T)<0)return 0;
 return 1;
}
const int U=44800;
struct Form {
 int c[4],a,b,d,r,s;
 int base(int n,int u,int j)const{return (j-320)*U+c[0]*(S-u)+c[1]*u+c[2]*(T-n)+c[3]*n;}
};
vector<Form> forms;
vector<R> Rows;
bool C[200][200][200];
R B[4],W[4];int q1[4],q0[4],ib[4],iw[4];
#include "pencil.hpp"
int j,n,u,pd,p1,d0,n0,p0lb,elb,m,r,best,lowest;
string detail;
bool excluded(int p0,int e,int fd=0,bool leaf=false){
 int p=max(0,max(p1,10-e)),d=max(0,max(d0,10-p0));
 if(!leaf)p=p1,d=d0;
 int nd=max(pd,fd-p0-e);
 int excess=-1e9;
 for(auto &f:forms){
  excess=max(excess,f.base(n,u,j)+f.r*p0+f.s*e+f.b*n0+f.a*p+f.d*d+max(0,nd-p-d)*min(f.a,f.d));
  if(excess>(m==1?0:best))return true;
 }
#ifdef DETAIL_M2
 if(leaf && m==2 && excess<=0){
   cout<<T;
   for(int z=1;z<4;z++)cout<<" "<<B[z].str();
   cout<<" "<<j<<" "<<n<<" "<<u<<" "<<nd<<" "<<d;
   for(int z=0;z<4;z++)cout<<" "<<W[z].str();
   cout<<" "<<excess<<'\n';
   return false;
 }
#else
 if(leaf &&excess<best){
  best=excess;
  detail=to_string(p0)+" "+to_string(e)+" "+to_string(nd)+" :";
  for(int i=0;i<(1<<m);i++)detail+=" "+W[i].str();
 }
#endif
 return false;
}
int f(R a){if(min(a.i,a.k)==0)return 46;if(min(a.i,a.k)==1)return max(a.i,a.k)==3?32:46;return 30;}
Form scalar;
bool scalarExcluded(){
 const auto& h=scalar;
 int i=B[1].i,k=B[1].k;
 return h.base(n,u,j)+h.a*n0+h.b*10+h.d*10-h.r-h.s*((1<<i)+(1<<k))>0;
}
int calls;
void rec(int t,int a,int b,int c,int d){
 ++calls;
 int l=1<<m;
 int al=max(a,p0lb),bl=max(b,elb);
 if(excluded(al,bl))return;
 if(t==l){
  int p0=c*2/l,e=d*2/l;
  if(p0<al||e<bl||p0+e<lowest)return;
  for(int z=0;z<2;z++)for(int i=0;i<l;i++){
   int v=0;
   for(int k=0;k<l;k++)v+=((i&k)&&__builtin_parity(i&k)?-1:1)*(z?W[k].n-B[k].n:W[k].u-B[k].u);
   v/=l;

   if(v<0||v>(z?q1:q0)[i])return;
  }
  int old=pd;
  if(pd==16){
   for(int a=0;a<4;a++)if(W[a].i==0||W[a].k==0){
    int small=0;
    for(int z=1;z<=3;z++)if((a&&a!=z?B[z].k:B[z].i)==1)small++;
    if(small)pd=32;
   }
  }
  if(m==2){
   pd=max(pd,pencilbound());
   if(pd<16&&p0<10)pd=16;
  }
  int oldj=j;
  if(m==1 && !p0 && !e && B[1].i && scalarExcluded()){
    int a=B[1].i;
    j=max(j,a>=4?178:a>=3?174:170);
  }
  bool eliminated=excluded(p0,e,f(W[0]),true);
  if(m==1&&!eliminated)assert(p0+e==0&&B[1].i&&scalarExcluded());
  j=oldj;
  pd=old;
  return;
 }
 for(int y=0;y<(int)Rows.size();y++){
  R w=Rows[y];

  // Q+R target ν+R weight (#M neq0 and R=0)=u−u_R.
  int v0=w.u-u+B[t].u;
  int v1=w.n-n+B[t].n;
  bool can=true;for(int x=0;x<t;x++)if(!C[ib[t^x]][iw[x]][y]){can=false;break;}
  if(!can)continue;
  W[t]=w;iw[t]=y;
  // wt(ν+Q) = (2/l)sum_R wt(Q+R) - wt(Q), separately on both sides.
  rec(t+1,max(a,abs(v0)),max(b,abs(v1)),c+(t? w.u:(1-l/2)*w.u),d+(t?w.n:(1-l/2)*w.n));
 }
}
int round4(int v){return v+(2-v+400)%4;}
int j3(){
 int ans=256;
 for(int h=1;h<=4;h++)for(int k=1;k<=4;k++)for(int g=1;g<=4;g++)for(int y=1;y<=4;y++){
  int v[]={0,B[1].i,B[2].i,B[3].i,h,k,g,y};
  bool bad=false;
  for(int i=4;i<8;i++)for(int j=i+1;j<8;j++)if(!tri(v[i],v[j],v[i^j]))bad=true;
  if(bad)continue;
  int l=0,o=0,e=0,high=0;
  bool hasq=false;
  for(int i=1;i<8;i++){
   l+=128-(128>>v[i]);o+=v[i]==1;e+=v[i]==4;high+=v[i]>=3;
   if(i<4&&!B[i].k)hasq=true;
  }
  l/=4;
  if(o==6)continue;
  int d=999;
  for(int z=0;z<128;z++){
    bool valid=true;int cost=0;
    for(int i=1;i<8;i++)if(z>>(i-1)&1){
      if(v[i]!=1){valid=false;break;}
      cost+=16;
    }
    if(!valid||cost>=d)continue;
    int req[8]={};
    for(int i=1;i<8;i++)for(int j=1;j<i;j++)
     if(v[i]==1&&v[j]==1&&!(z>>(i-1)&1)&&!(z>>(j-1)&1))
       for(int p=1;p<8;p++)if(!__builtin_parity(p&i)&&!__builtin_parity(p&j))
          req[p]=v[i^j]==1?((z>>((i^j)-1)&1)?8:16):9;
    sort(req+1,req+8,greater<int>());
    d=min(d,cost+max({hasq?10:4,req[1]+max(4,req[2]+req[3])}));
  }
  int minj=high?158:150;
  if(high>=2)minj=max(minj,170);
  if(e>=2)minj=max(minj,178);
  if(e)minj=max(minj,166);
  if(hasq&&high>=2)minj=max(minj,174);
  for(int i=1;i<8;i++)for(int j=1;j<i;j++){
    if(v[i]>=3&&v[j]>=3&&v[i^j]>2&&max(v[i],v[j])==4)minj=max(minj,178);

  }
  ans=min(ans,round4(max(l+d,minj)));
 }
 return ans;
}
int bound(int largest,int mink){
 if(r==0)return 138;
 if(r==1)return !mink?186:array<int,5>{138,158,158,166,174}[largest];
 int a=B[1].i,b=B[2].i,c=B[3].i;
 int j2=!mink?186:c>=3?(a==1&&b==2&&c==3?174:178):(a==1&&b==1&&c==2?170:174);
 static int cache[5][5][5][2];
 int& v=cache[a][b][c][!mink];
 if(!v)v=min(j2,j3());
#ifdef PLANE_ONLY
 return j2;
#else
 return v;
#endif
}

int main(){
 auto &h0=scalar;
 if(!(cin>>h0.c[0]>>h0.c[1]>>h0.c[2]>>h0.c[3]>>h0.a>>h0.b>>h0.d>>h0.r>>h0.s))return 2;
 Form h;
 while(cin>>h.c[0]>>h.c[1]>>h.c[2]>>h.c[3]>>h.a>>h.b>>h.d>>h.r>>h.s)forms.push_back(h);
 for(T=120;T<=136;T+=16){
  S=256-T;Rows.clear();
  for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
   if(i+k==4&&a*b*(128-T)<0)continue;
   if((i==4&&!a)||(k==4&&!b))continue;
   int w=128-a*(128>>i),n=(w+T-128+b*(128>>k))/2,u=w-n;
   if(u>=0&&n>=0&&u<=S&&n<=T)Rows.push_back({i,k,u,n});
  }
  int N=Rows.size();cerr<<N<<endl;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(Rows[i],Rows[j],Rows[k]);
  for(m=0;m<=2;m++){
   int l=1<<m;
   int open=0,count=0,all=0;
   for(int x=0;x<(m?N:1);x++)for(int y=x;y<(m==2?N:x+1);y++)for(int z=y;z<(m==2?N:y+1);z++){
    if(m&&Rows[x].n+Rows[x].u==0)continue;
    if(m==2&&(!Rows[y].n&&!Rows[y].u || !Rows[z].n&&!Rows[z].u))continue;
    if(m==2&&!C[x][y][z])continue;
    all++;
    B[0]=R{0,4,0,0};B[1]=Rows[x];B[2]=Rows[y];B[3]=Rows[z];ib[1]=x;ib[2]=y;ib[3]=z;
    u=n=0;
    int minik=4,mink=4;
    for(int i=1;i<l;i++){u+=B[i].u;n+=B[i].n;minik=min({minik,B[i].i,B[i].k});mink=min(mink,B[i].k);}
    u=u*2/l;n=n*2/l;
    q0[0]=S-u;q1[0]=T-n;
    for(int i=1;i<l;i++){int k=m==2?(i==3?3:3^i):0;q0[i]=u-B[k].u;q1[i]=n-B[k].n;}
    r=m-(m>0&&!B[1].i);if(m&&!B[l-1].i)r=0;
    int a=m?B[l-1].i:0;
    j=bound(a,mink);
    p0lb=elb=d0=p1=n0=pd=0;
    lowest=0;
    if(m<=1){
      d0=p1=10;pd=30;
      if(n==0)n0=10;
      if(m&&B[1].i==3&&B[1].k==1&&n<=36)n0=3;
    }
    else {
      pd=minik<=1?16:0;
      if(!minik)pd=30;
      if(B[1].k==1&&B[2].k==1&&B[3].i==1)pd=30;
      for(int i=1;i<l;i++)for(int j=1;j<l;j++)if(i!=j&&B[i].k==1&&B[j].k==1&&B[i^j].i==1)pd=30;
      if(r==2)lowest=0;
      if(u==S)d0=10;
      if(n==0)n0=10;
      if(!mink&&B[1].i==1&&B[1].k==3&&n<=36)n0=3;
    }
    best=1;
    detail="";
#ifdef DETAIL_M2
    if(m!=2)continue;
#endif
    if(excluded(0,0))continue;
    count++;
    if(!m){excluded(0,0,30,true);}
    else rec(0,0,0,0,0);
    if(!detail.empty()){
     if(m==1){
       assert(detail.rfind("0 0 ",0)==0 && scalarExcluded());
     }
     if(m==2)assert(B[1].i);
     open++;cout<<T<<" "<<m<<" "<<n<<" "<<u<<" : ";
     for(int i=1;i<l;i++)cout<<B[i].str()<<" ";
     cout<<endl;
    }
   }
   cerr<<T<<" "<<m<<" "<<all<<" -> "<<count<<" -> "<<open<<endl;
  }
 }
}
