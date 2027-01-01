// Balanced variation dimension two. See detplane1024.md.
// Includes the previous orbit reduction and its price test from check_uvrefine.cpp.
#include<bits/stdc++.h>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main upstream_main
#include "check_balvar8.cpp"
#undef main
#pragma GCC diagnostic pop
namespace uv_six {
using namespace std;
using Lin=array<int,6>;
using TS=array<int,8>;
const int N=32768;
int rank2[N],typ[N],floor6[N],idx[64],mon[15],prod[N][15],q,C;
int pc(int a){return __builtin_popcount(a);}
int lb(int a){return __builtin_ctz(a);}
int wg(int x,int y){
 int t=0;while(y){t^=prod[x][lb(y)];y&=y-1;}return t;
}
int rk(int x){
 Lin m={},p={};int r=0;
 while(x){int b=mon[lb(x)],i=lb(b),j=lb(b^(1<<i));m[i]|=1<<j;m[j]|=1<<i;x&=x-1;}
 for(int a:m)while(a){int &b=p[lb(a)];if(!b){b=a;r++;break;}a^=b;}
 return r;
}
Lin id={1,2,4,8,16,32};
int ap(Lin m,int x){int y=0;while(x)y^=m[lb(x)],x&=x-1;return y;}
Lin mul(Lin a,Lin b){for(auto&t:b)t=ap(a,t);return b;}
struct Op{
 int a[256],b[128];
 Op(Lin g){
  int l[15]={};for(int i=0;i<15;i++){
   int p=mon[i],j=lb(p),k=lb(p^(1<<j));
   for(int x=g[j];x;x&=x-1)for(int y=g[k];y;y&=y-1)if(lb(x)!=lb(y))l[i]^=1<<idx[(x&-x)|(y&-y)];
  }
  a[0]=b[0]=0;
  for(int i=1;i<256;i++)a[i]=a[i&(i-1)]^l[lb(i)];
  for(int i=1;i<128;i++)b[i]=b[i&(i-1)]^l[8+lb(i)];
 }
 int operator()(int i){return a[i&255]^b[i>>8];}
};
// Traverse the first polar orbits. Non-tree edges give generators fixing
// the representative. Any subset suffices to reduce the second polar.
vector<pair<int,int>> pairs(){
 int t=0;
 for(int i=0;i<64;i++)if(pc(i)==2)mon[t]=i,idx[i]=t++;
 for(int x=1;x<N;x++){
  int a=mon[lb(x)];rank2[x]=rk(x);
  floor6[x]=rank2[x]+2;
  for(int j=0;j<15;j++)prod[x][j]=prod[x&(x-1)][j]^((a&mon[j])?0:1<<idx[63^a^mon[j]]);
 }
 for(int x:{3,12,48})if(x<48 || ::r==3){C^=wg(q,1<<idx[x]);q^=1<<idx[x];}
 assert(rank2[q]==2*::r && floor6[C]==(::r==3?8:4));

 vector<Lin> gs;vector<Op> ops;
 auto gen=(::r==3)?vector<int>{1,2,4,8,16,32,5,20,21}:vector<int>{1,2,4,8,5,16,32,64,128};
 for(int x:gen){
  Lin g=id;
  if(::r==3||x<16){for(int &y:g)if((y&21?2*y:y/2)&x)y^=x;}
  else if(x==16)g[4]^=1;
  else if(x==32)g[5]^=1;
  else if(x==64)swap(g[4],g[5]);
  else g[5]^=16;
  gs.push_back(g);ops.emplace_back(g);assert(ops.back()(q)==q);
 }
 vector<pair<int,int>> ret;
 vector<Lin> f(N),b(N);vector<int> todo;
 for(int i=0;i<N;i++)if(!f[i][0]){
   todo.push_back(i);f[i]=b[i]=id;set<Lin> st;
   while(todo.size()){
    int a=todo.back();todo.pop_back();
    for(int k=0;k<int(gs.size());k++){
     int z=ops[k](a);
     if(!f[z][0])f[z]=mul(gs[k],f[a]),b[z]=mul(b[a],gs[k]),todo.push_back(z);
     else st.insert(mul(b[z],mul(gs[k],f[a])));
    }
   }
   vector<Lin> v(st.begin(),st.end());shuffle(v.begin(),v.end(),mt19937(42));
   if(v.size()>28)v.resize(28);vector<Op> h;
   for(auto g:v){h.emplace_back(g);assert(h.back()(i)==i&&h.back()(q)==q);}
   vector<char> seen(N);
   for(int j=0;j<N;j++)if(!seen[j]){
    ret.emplace_back(i,j);seen[j]=1;todo.push_back(j);
    while(todo.size()){
     int a=todo.back();todo.pop_back();
     for(auto&g:h){int z=g(a);if(!seen[z])seen[z]=1,todo.push_back(z);}
    }
   }
 }
 return ret;
}
struct Row{int j,f,jb,fb,best=1000000,Jbest,Fbest;TS forms={};};
map<unsigned,vector<int>> cells;
vector<Row> rows;
int iw(int p){return 32-(32>>(rank2[p]/2));}
// Entries Z are the actual residual polar forms, indexed by the label mask.

int beta(int i,int k,bool adj){
 // residual transform, maximizing over overlap
 int a=32>>i,b=32>>k,x=1<<(2*i),y=1<<(2*k);
 auto gain=[&](int m){return max(0,m-(adj?8:0));};
 int v=min(x,y),l=max(0,x+y-64);
 auto total=[&](int o){
  return 4*((x-o)*gain(a)+(y-o)*gain(b))+2*o*(gain(a+b)+gain(abs(a-b)));
 };
 return max(total(l),total(v));
}

bool valid(int x,int i){return x==32-(32>>i)||x==32+(32>>i)||(i<3&&x==32);}
int subprice(TS Z,int a,int v,int da){
 int T1=Z[1]^(a&2?q:0),T2=Z[2]^(a&1?q:0);
 int i=rank2[T1]/2,j=rank2[T2]/2,k=rank2[T1^T2]/2;
 int gam=0;for(int m=4;m<8;m++)gam+=32*((1<<(rank2[Z[m]]/2))+ (a?(1<<(rank2[Z[m]^q]/2)):0));
 int all=128*((1<<(rank2[Z[4]]/2))+(a?(1<<(rank2[Z[4]^q]/2)):0));
 int ans=1<<20;
 for(int x=0;x<=64;x+=4)if(valid(x,i))
 for(int y=0;y<=64;y+=4)if(valid(y,j))
 for(int z=0;z<=64;z+=4)if(valid(z,k)&&tri(x,y,z)&&x+y+z<=128){
  int s=64-(x+y+z)/2;
  // s=64 implies both projections zero
  int err=s==64?floor6[C^wg(q,Z[4])]:0;
  int M=max((a?18:16)*s-gam,18*s-all-(a?0:128));
  int points=v;
  if(da && (x==0||x==64||y==0||y==64||z==0||z==64||(!i&&!j)))points=max(v,8);
  int floor=max(err*252+126*points,112*points+7*M);
  ans=min(ans,(64-s)*126+floor);
 }
 return ans;
}

int rowsix(int p,int v){
 int r=0;while(p){int m=mon[lb(p)];p&=p-1;int x=m&-m,y=x^m;if(v&x)r^=y;if(v&y)r^=x;}
 return r;
}
int defect(int l,int D){
 if(!D)return 0;
 int parity=pc(l&D)%2;
 if(rank2[l]==2){
  if(parity)return 3;
  int a=0,b=0;
  for(int v=1;v<64;v*=2){
   int w=rowsix(l,v);if(!a)a=w;else if(w&&a!=w){b=w;break;}
  }
  int r=(rowsix(D,a)!=0)+(rowsix(D,b)!=0)+(rowsix(D,a^b)!=0);
  return r==3?4:r;
 }
 if(rank2[l]==4){
  int u=0,v=0;
  for(int h=1;h<64;h++)if(!rowsix(l,h)){if(!u)u=h;else{v=h;break;}}
  int T=0;
  for(int p=D;p;p&=p-1){
   int m=mon[lb(p)]^63;
   for(int h=m;h;h&=h-1)if(u&(h&-h))
   for(int k=m^(h&-h);k;k&=k-1)if(v&(k&-k))T^=1<<idx[m^(k&-k)^(h&-h)];
  }
  if(T&&T!=l)return max(parity,(iw(T)+iw(T^l)-24)/8);
 }
 return parity;
}
constexpr int cap=3128*18;
int gamma6[N];

int restr[64][N]; vector<int> space[64];
void gammaInit(){
 for(int v=1;v<64;v++){
   int x=v&-v;
   for(int a=1;a<N;a++){
     int t=mon[lb(a)],i=0;
     if(!(t&x))i=a&-a;
     else for(int d=v^x;d;d&=d-1)if((d&-d)!=(t^x))i^=1<<idx[(t^x)^(d&-d)];
     restr[v][a]=restr[v][a&(a-1)]^i;
   }
   for(int a=0;a<N;a++)if(restr[v][a]==a)space[v].push_back(a);
 }
 for(int a=1;a<N;a++)gamma6[a]=gamma6[a&(a-1)]^wg(a&(a-1),a&-a);
}
int jp(TS Z,int j,int H,bool high){
 int P=Z[1],R=Z[2],S=Z[4];
 int ms=0;for(int x:Z)ms+=iw(x);
 int mh=0;for(int i=0;i<4;i++)mh+=iw(H^Z[i]);
 int jt=0;
 for(int a:{j,j+1,j+4,j+5}){
  if(!a){
   int m=ms*63+108*max(0,mh/2-ms/4);
   jt+=max(m,floor6[C]*504);
   continue;
  }
  int D=C^((a&4)?wg(P,R):(a&1)?wg(R,S):wg(P,S));int l=Z[a];
  int d=iw(l)+(!l?2*floor6[D]:min(32-iw(l),2*defect(l,D)));
  jt+=16*504+126*d;
  if(a&4){
   int fp=gamma6[P]^wg(P,H),fr=gamma6[R]^wg(R,H);
   for(int G:{fp,fr,fp^fr})jt+=54*max(0,floor6[G]+floor6[G^D]-d);
  }else{
   int e=(!l?floor6[D]:defect(l,D));
   int un=iw(l);
   int s0=mh/2-un/2-32;
   if(!high){
    int O=a&2?P:R;
    auto low=[&](int F){return (iw(F)+iw(F^l)-un)/2;};
    s0=max(s0,min(low(H),low(H^O)));
   }
   jt+=108*max(0,s0-e);
  }
 }
 return jt;
}
int restrict_b=-1;
int classfloor(TS Z,int a,int p,int d,int mode,int width=32){
 int T1=Z[1]^(a&2?q:0),T2=Z[2]^(a&1?q:0);
 int i=rank2[T1]/2,j=rank2[T2]/2,k=rank2[T1^T2]/2;
 int gam=0;for(int m=4;m<8;m++)gam+=32*((1<<(rank2[Z[m]]/2))+ (a?(1<<(rank2[Z[m]^q]/2)):0));
 int all=128*((1<<(rank2[Z[4]]/2))+(a?(1<<(rank2[Z[4]^q]/2)):0));
 int ans=1<<20;
 for(int x=0;x<=64;x+=4)if(valid(x,i))
 for(int y=0;y<=64;y+=4)if(valid(y,j))
 for(int z=0;z<=64;z+=4)if(valid(z,k)&&tri(x,y,z)&&x+y+z<=128){
  int s=64-(x+y+z)/2;
  if((a&1)==restrict_b&&x!=32)continue;
  int err=s==64?floor6[C^wg(q,Z[4])]:0;
  int M=max((a?18:16)*s-gam,18*s-all-(a?0:128));
  int v=p;
  if(mode==2&&(x==0||x==64||y==0||y==64||z==0||z==64||(!i&&!j)))v=max(p,8);
  int w=mode==0?0:mode==1?s:max(0,s-width);
  int dd=max(0,(d-x-y-z)/4);
  int b=max(err,(M-2*v)/36);
  for(int e:{b,b+1}){
   int f=(64-s)*126+252*e+max(126*v,108*v+9*(M-36*e))+108*max({0,dd-e,w-e-v});
   ans=min(ans,f);
  }
 }
 return ans;
}
using Word=uint64_t;
using Small=vector<array<int,3>>;
Word aff6[128],quad[N];
int wt(Word a){return __builtin_popcountll(a);}
void pre(){
 for(int i=0;i<128;i++)for(int j=0;j<64;j++)if(pc(i&j)%2^(i>>6))aff6[i]|=Word(1)<<j;
 for(int i=1;i<N;i++){
  int x=mon[lb(i)],a=x&-x;
  quad[i]=quad[i&(i-1)]^(aff6[a]&aff6[x^a]);
 }
}
map<array<int,6>,Small> cache;
const Small &table(int X,int Y,int H,int a,int k,int n=0){
 auto &u=cache[{X,Y,H,a,k,n}];
 if(u.size())return u;
 int best[65][65];memset(best,77,sizeof best);
 int num=n?64:128;
 Word mask=n?~aff6[n]:~Word(0);
 for(int i=0;i<num;i++){
  Word A=aff6[n&&i>=32?64+((i-32)&(n-1))+2*((i-32)&-n):n?(i&(n-1))+2*(i&-n):i]^quad[X];
  for(int j=0;j<num;j++){
   Word B=aff6[n&&j>=32?64+((j-32)&(n-1))+2*((j-32)&-n):n?(j&(n-1))+2*(j&-n):j]^quad[Y];
   Word Z=~(A|B)&mask;
   int s=wt(Z);
   Word V=((a&2?~A:A)&(a&1?~B:B))^quad[H];
   int *b=best[s];
   for(int l=0;l<num;l++){
    Word G=(V^aff6[n&&l>=32?64+((l-32)&(n-1))+2*((l-32)&-n):n?(l&(n-1))+2*(l&-n):l])&mask;
    int p=wt(G),d=wt(Z&G);
    b[p]=min(b[p],k?s-d:d);
   }
  }
 }
 for(int s=0;s<=64;s++){
  int d=100;
  for(int p=0;p<=64;p++)if(best[s][p]<d)u.push_back({s,p,d=best[s][p]});
 }
 return u;
}
int exact(TS Z,int a,int s,int p,int d){
 if((a&1)==restrict_b&&s>32)return 100000;
 int gam=0;for(int m=4;m<8;m++)gam+=32*((1<<(rank2[Z[m]]/2))+ (a?(1<<(rank2[Z[m]^q]/2)):0));
 int all=128*((1<<(rank2[Z[4]]/2))+(a?(1<<(rank2[Z[4]^q]/2)):0));
 int err=s==64?floor6[C^wg(q,Z[4])]:0;
 int M=max((a?18:16)*s-gam,18*s-all-(a?0:128));
 int v=p;
 int ans=1000000;
 int b=max(err,(M-2*v)/36);
 for(int e:{b,b+1}){
   int f=(64-s)*126+252*e+max(126*v,108*v+9*(M-36*e))+108*max(0,d-e);
   ans=min(ans,f);
 }
 return ans;
}
int exact6(TS Z,int a,int X,int Y,int H,bool k){
 int ans=100000;
 for(auto [s,p,d]:table(X,Y,H,a,k))ans=min(ans,exact(Z,a,s,p,d));
 return ans;
}
int exact5(TS Z,int a,int X,int Y,int H,int Q,int n){
 int ans=100000;
 auto &L=table(X,Y,H,a,a==3,n);
 auto &M=table(X,Y,H^Q,a,a!=3,n);
 for(auto [s,p,d]:L)for(auto [t,k,w]:M)ans=min(ans,exact(Z,a,s+t,p+k,d+w));
 return ans;
}
int price(Row&g,TS Z,int PR){
 int P=Z[1],R=Z[2],S=Z[4],j=0;
 for(int a:{g.j,g.j+1,g.j+4,g.j+5}){
   if(!a){
    int m=0;for(int p:Z)m+=iw(p);
    j+=max(floor6[C]*504,m*63);continue;
   }
   int D=C^((a&4)?PR:(a&1)?wg(R,S):wg(P,S));int l=Z[a];
   j+=16*504;
   if(!l)j+=floor6[D]*252;
   else {
    int e=pc(l&D)%2;
    j+=iw(l)*126+e*252;
   }
 }
 j=max(j,g.jb);
 int c0=0,c1=0;
 for(int a:{g.f,g.f+1}){
  int G=wg(P^((a&2)?q:0),R^((a&1)?q:0));
  c0+=floor6[G];c1+=floor6[G^C^wg(q,S)];
 }
 int b=0;
 for(int a:{4+g.f,5+g.f})b+=1<<(rank2[Z[a]]/2);
 int paired=max({c1*252,126*min(iw(P),iw(P^q)),108*c1+7*(7*128-128*b)});
 int f=g.fb-(max(0,7*(7*128-128*b)))+paired+108*c0;

 if(j+f>3128*18)return j+f;
 int jnew=0;
 for(int a:{g.j,g.j+1,g.j+4,g.j+5}){
  if(!a){
   int m=0;for(int p:Z)m+=iw(p);
   jnew+=max(floor6[C]*504,m*63);continue;
  }
  int D=C^((a&4)?PR:(a&1)?wg(R,S):wg(P,S));int l=Z[a];
  jnew+=16*504;
  if(!l)jnew+=floor6[D]*252;
  else jnew+=iw(l)*126+min(32-iw(l),2*defect(l,D))*126;
 }
 j=max(j,jnew);
 if(g.j==0){
   int v[3]={rank2[P]/2,rank2[S]/2,rank2[S^P]/2};
   sort(v,v+3);
   int jj=0;for(int i:v)jj+=256-(128>>i);
   int floorj=v[0]?72:v[1]?((v[1]>1)?73:71):71;
   j=max(j,max(floorj*504,jj*63));
 }
 if(j+f>3128*18)return j+f;
 // F
 int pf=g.fb-(max(0,7*(7*128-128*b)));
 int X=P^(g.f?q:0), M=R, N1=R^q;
 int D=S^(g.f?0:R)^P;
 int G=wg(X,R),K=wg(X,N1),B=C^wg(q,S);
 int c00=floor6[G],c01=floor6[K],c10=floor6[G^B],c11=floor6[K^B];
 int i0=Z[4+g.f],i1=i0^P;
 int price0=beta(rank2[i0]/2,rank2[i1]/2,false)+beta(rank2[i0^q]/2,rank2[i1^q]/2,true);
 int altpair=g.f?max(paired,112*c1+7*(1152-price0)):paired;
 int ff=subprice(Z,g.f,c00,0)+subprice(Z,g.f+1,c01,0)+16*504;
 int ffc=subprice(Z,g.f,c00,1)+subprice(Z,g.f+1,c01,1)+16*504;
 ff-=108*c0;
 auto floorp=[&](int H,int L){return max(0,(iw(H)+iw(H^X)+iw(H^L)+iw(H^L^X)-64)/2);};
 auto resolve=[&](int mp,int d0,int d1){
  int m0=max(2*c10,d0),m1=max(2*c11,d1);
  int direct=126*(m0+m1);
  return mp*108+max(pf+max(direct,paired),ff+max(direct,altpair));
 };
 int extra=max(resolve(c0,8,8),ffc+altpair);
 if(j+pf+paired+108*c0>3128*18)return j+pf+paired+108*c0;
 for(int H=0;H<N&&j+extra>3128*18;H++){
  if(H&q&-q)continue;
  int d0=min(iw(D^H),iw(D^H^q)),d1=min(iw(D^H^P),iw(D^H^P^q));
  if(j+resolve(c0,d0,d1)>3128*18)continue;
  int A0=max(c00,min(floorp(H,M),floorp(H^q,M)));
  int A1=max(c01,min(floorp(H,N1),floorp(H^q,N1)));
  extra=min(extra,resolve(A0+A1,d0,d1));
 }
 f=max(f,extra);
 if(j+f<g.best)g.best=j+f,g.Jbest=j,g.Fbest=f;
 return j+f;
}
int corrected(Row&g,TS Z,int PR){
 int P=Z[1],R=Z[2],S=Z[4],j=0;
 for(int a:{g.j,g.j+1,g.j+4,g.j+5}){
   if(!a){
    int m=0;for(int p:Z)m+=iw(p);
    j+=max(floor6[C]*504,m*63);continue;
   }
   int D=C^((a&4)?PR:(a&1)?wg(R,S):wg(P,S));int l=Z[a];
   j+=16*504;
   if(!l)j+=floor6[D]*252;
   else {
    int e=pc(l&D)%2;
    j+=iw(l)*126+e*252;
   }
 }
 j=max(j,g.jb);
 int c0=0,c1=0;
 for(int a:{g.f,g.f+1}){
  int G=wg(P^((a&2)?q:0),R^((a&1)?q:0));
  c0+=floor6[G];c1+=floor6[G^C^wg(q,S)];
 }
 int b=0;
 for(int a:{4+g.f,5+g.f})b+=1<<(rank2[Z[a]]/2);
 int paired=max({c1*252,126*min(iw(P),iw(P^q)),108*c1+7*(7*128-128*b)});
 int f=g.fb-(max(0,7*(7*128-128*b)))+paired+108*c0;

 if(j+f>3128*18)return j+f;
 int jnew=0;
 for(int a:{g.j,g.j+1,g.j+4,g.j+5}){
  if(!a){
   int m=0;for(int p:Z)m+=iw(p);
   jnew+=max(floor6[C]*504,m*63);continue;
  }
  int D=C^((a&4)?PR:(a&1)?wg(R,S):wg(P,S));int l=Z[a];
  jnew+=16*504;
  if(!l)jnew+=floor6[D]*252;
  else jnew+=iw(l)*126+min(32-iw(l),2*defect(l,D))*126;
 }
 j=max(j,jnew);
 if(g.j==0){
   int v[3]={rank2[P]/2,rank2[S]/2,rank2[S^P]/2};
   sort(v,v+3);
   int jj=0;for(int i:v)jj+=256-(128>>i);
   int floorj=v[0]?76:v[1]>1?74:v[1]?73:72;
   if(restrict_b==2)floorj=v[1]>1?80:76;
   if(!v[2])floorj=(!R || (rank2[R]==2&&rank2[R^q]>=4))?71:73;
   j=max(j,max(floorj*504,jj*63));
 }
 if(j+f>3128*18)return j+f;
 // F
 int pf=g.fb-(max(0,7*(7*128-128*b)));
 int X=P^(g.f?q:0), M=R, N1=R^q;
 int D=S^(g.f?0:R)^P;
 int G=wg(X,R),K=wg(X,N1),B=C^wg(q,S);
 int c00=floor6[G],c01=floor6[K],c10=floor6[G^B],c11=floor6[K^B];
 int i0=Z[4+g.f],i1=i0^P;
 int price0=beta(rank2[i0]/2,rank2[i1]/2,false)+beta(rank2[i0^q]/2,rank2[i1^q]/2,true);
 int altpair=g.f?max(paired,112*c1+7*(1152-price0)):paired;
 int ff=subprice(Z,g.f,c00,0)+subprice(Z,g.f+1,c01,0)+16*504;
 int ffc=subprice(Z,g.f,c00,1)+subprice(Z,g.f+1,c01,1)+16*504;
 ff-=108*c0;
 auto floorp=[&](int H,int L){return max(0,(iw(H)+iw(H^X)+iw(H^L)+iw(H^L^X)-64)/2);};
 auto resolve=[&](int mp,int d0,int d1){
  int m0=max(2*c10,d0),m1=max(2*c11,d1);
  int direct=126*(m0+m1);
  return mp*108+max(pf+max(direct,paired),ff+max(direct,altpair));
 };
 int extra=max(resolve(c0,8,8),ffc+altpair);
 if(j+pf+paired+108*c0>cap)return j+pf+paired+108*c0;
 if(j+extra<=cap){
    int ax=classfloor(Z,g.f,c00,0,2)+classfloor(Z,g.f+1,c01,0,2)+16*504;
    int pair0=altpair;
    pair0=max(pair0,126*16);
    extra=max(extra,ax+pair0);
    if(j+extra<=cap){
    int ct[2][33][33]={};
    for(int v=1;v<64;v++){
      auto r=restr[v];
      int hX=r[X],hY=r[R],hQ=r[q],hD=r[D],hP=r[P];
      int sx=32-(iw(hX)+iw(hY)+iw(hX^hY))/4;
      int sy=32-(iw(hX)+iw(hY^hQ)+iw(hX^hY^hQ))/4;
      auto floor=[&](int k,int p){
        int width=k?sy:sx;
        int &u=ct[k][p][width];
        if(!u)u=classfloor(Z,g.f+k,p,0,2,width);
        return u;
      };
      int hmi=iw(hQ)/2;
      int d0=max(2*c10,hmi),d1=max(2*c11,hmi);
      if(j+floor(0,c00)+floor(1,c01)+16*504+max(altpair,126*(d0+d1))>cap)continue;
      for(int H:space[v]){
        int wt0=(iw(H^hD)+iw(H^hD^hQ))/2;
        int wt1=(iw(H^hD^hP)+iw(H^hD^hP^hQ))/2;
        int pp=max(altpair,126*(max(2*c10,wt0)+max(2*c11,wt1)));
        if(j+floor(0,c00)+floor(1,c01)+16*504+pp>cap)continue;
        auto ap=[&](int A,int Y){return max(0,(iw(A)+iw(A^hX)+iw(A^Y)+iw(A^Y^hX)-64)/4);};
        int m0=max(c00,ap(H,hY)+ap(H^hQ,hY));
        int m1=max(c01,ap(H,hY^hQ)+ap(H^hQ,hY^hQ));
        int rprice=max(resolve(m0+m1,wt0,wt1),floor(0,m0)+floor(1,m1)+16*504+pp);
        if(j+rprice<=cap){
           int e0=exact5(Z,g.f,hX,hY,H,hQ,v&-v);int e1=exact5(Z,g.f+1,hX,hY^hQ,H,hQ,v&-v); rprice=max(rprice,e0+e1+16*504+pp);if(j+rprice>cap)continue;
           return j+rprice;
        }
      }
    }}
 }
 for(int H=0;H<N;H++){
   int d0=min(iw(D^H),iw(D^H^q)),d1=min(iw(D^H^P),iw(D^H^P^q));
   if(j+resolve(c0,d0,d1)>cap)continue;
   int A0=max(c00,min(floorp(H,M),floorp(H^q,M)));
   int A1=max(c01,min(floorp(H,N1),floorp(H^q,N1)));
   int cc=resolve(A0+A1,d0,d1);
   if(j+cc>cap)continue;
   int j1=max(j,jp(Z,g.j,H,false));
   if(j1+cc>cap)continue;
   for(int z0:{0,q})for(int z1:{0,q})for(int e:{0,q}){
    int Z0=H^z0,Z1=H^z1;
    int u0=max(c00,floorp(Z0,M)),u1=max(c01,floorp(Z1,N1));
    int dd=resolve(u0+u1,iw(D^Z0^e),iw(D^Z1^P^q^e));
    if(j1+dd>cap)continue;
    int a0=classfloor(Z,g.f,u0,iw(Z0)+iw(Z0^X)+iw(Z0^M)+iw(Z0^X^M),z0?1:0);
    int a1=classfloor(Z,g.f+1,u1,iw(Z1)+iw(Z1^X)+iw(Z1^N1)+iw(Z1^X^N1),bool(z1)!=bool(g.f));
    int paired1=max(altpair,126*(max(2*c10,iw(D^Z0^e))+max(2*c11,iw(D^Z1^P^q^e))));
    dd=max(dd,a0+a1+paired1+16*504);
    if(j1+dd>cap)continue;
    a0=exact6(Z,g.f,X,M,Z0,z0);a1=exact6(Z,g.f+1,X,N1,Z1,bool(z1)!=bool(g.f));dd=max(dd,a0+a1+paired1+16*504);if(j1+dd>cap)continue;
    return j1+dd;
   }
 }
 return cap+1;
}
void add_row(Row a){
  unsigned t=0;
  for(int i=1;i<=7;i++){t|=(a.forms[i]/10*4+a.forms[i]%10)<<(4*i-4);}
  cells[t].push_back(rows.size());rows.push_back(a);
}
void scan(){
 auto v=pairs();gammaInit();pre();
 set<int> initial,refined;
 map<TS,int> results;
 int count=0;
 for(int x=0;x<N;x++)typ[x]=rank2[x]*2+rank2[x^q]/2;
 unordered_map<unsigned,vector<int>> U(cells.begin(),cells.end());
 for(auto [P,R]:v){
  unsigned k=typ[P]+(typ[R]<<4)+(typ[P^R]<<8);
  int PR=wg(P,R);
  for(int S=0;S<N;S++){
   auto it=U.find(k+(typ[S]<<12)+(typ[S^P]<<16)+(typ[S^R]<<20)+(typ[S^P^R]<<24));
   if(it==U.end())continue;
   for(int i:it->second){
    TS z={0,P,R,P^R,S,P^S,R^S,P^R^S};
    auto &a=rows[i];
    if(price(a,z,PR)>cap)continue;
    initial.insert(i);
    if(refined.count(i)&&(P||!S))continue;  // Check the rank-four alternative for every applicable triple.
    int v=corrected(a,z,PR);
    if(v>cap)continue;
    assert(a.j==0 && a.f==2);
    // For P=0 and S nonzero split according to the global v-label rank.
    if(!P&&S){
     bool pass=false;
     for(restrict_b=2;restrict_b>=0;restrict_b--)if(corrected(a,z,PR)<=cap){
      assert(restrict_b!=2);
      pass=true;break;
     }
     restrict_b=-1;
     if(!pass)continue;
    }
    refined.insert(i);
    results[a.forms]=i;
   }
  }
 }
 set<TS> canon;
 for(auto [z,i]:results){
  TS best=z;bool ok=true;
  for(int b=0;b<4;b++){
   TS y=z;
   if(b&1)swap(y[2],y[3]),swap(y[6],y[7]);
   if(b&2)swap(y[4],y[5]),swap(y[6],y[7]);
   if(!results.count(y))ok=false;
   best=min(best,y);
  }
  if(!ok)continue;
  count++;
  if(canon.insert(best).second){
   cout<<results.at(best);
   for(int a=1;a<8;a++)cout<<" "<<setfill('0')<<setw(2)<<best[a];
   cout<<"\n";
  }
 }
 cout<<"Initial "<<initial.size()<<", refined "<<refined.size()<<", all shears "<<count<<", representatives "<<canon.size()<<endl;
 assert(initial.size()==150 && refined.size()==7 && count==3 && canon.size()==3);
}
}
void get_rows(int a){
 if(a<8){
  for(auto p:V){
   R[a]=p;
   bool good=true;
   for(int b=1;b<a;b++)if((a^b)<b&&!ok(a,b,a^b))good=false;
   if(good)get_rows(a+1);
  }
  return;
 }
 init();
 for(int x:{0,2})for(int y:{0,2}){
  int jc=51<<x,fc=51<<y;
  uv_six::Row z;
  z.j=x; z.f=y;
  z.jb=jbound(jc); z.fb=fbound(fc);
  if(z.jb+z.fb+jfurther(jc)+puv(fc&15)>3128*18)continue;
  for(int b=1;b<=7;b++)z.forms[b]=10*I(b)+K(b);
  uv_six::add_row(z);
 }
}
int main(){
 d=2;r=2;n=64;w=4;R[0]={0,r};
 for(int i=0;i<=3;i++)for(int k=0;k<=3;k++)if(tri(i,k,r))V.push_back({i,k});
 get_rows(1);
 uv_six::scan();
}
