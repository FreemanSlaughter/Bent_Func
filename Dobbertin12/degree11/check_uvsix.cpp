// Weight 1024, varying uv on a plane, residual ranks six (default) and four.
// The upstream main uses implicit return zero. It is renamed and never called.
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
 if(j+f<g.best)g.best=j+f,g.Jbest=j,g.Fbest=f;
 return j+f;
}
void add_row(Row a){
  unsigned t=0;
  for(int i=1;i<=7;i++){t|=(a.forms[i]/10*4+a.forms[i]%10)<<(4*i-4);}
  cells[t].push_back(rows.size());rows.push_back(a);
}
void scan(){
 auto v=pairs();
 for(int x=0;x<N;x++)typ[x]=rank2[x]*2+rank2[x^q]/2;
 unordered_map<unsigned,vector<int>> U(cells.begin(),cells.end());
 for(auto [P,R]:v){
  unsigned k=typ[P]+(typ[R]<<4)+(typ[P^R]<<8);
  int PR=wg(P,R);
  for(int S=0;S<N;S++){
   auto it=U.find(k+(typ[S]<<12)+(typ[S^P]<<16)+(typ[S^R]<<20)+(typ[S^P^R]<<24));
   if(it==U.end())continue;
   for(int i:it->second)price(rows[i],{0,P,R,P^R,S,P^S,R^S,P^R^S},PR);
  }
 }
 int count=0;
 for(auto&x:rows)if(x.best<=3128*18){
   count++;cout<<x.j<<" "<<x.f<<" "<<x.Jbest<<" "<<x.Fbest<<" ";for(int i=1;i<=7;i++)cout<<setfill('0')<<setw(2)<<x.forms[i]<<" ";cout<<endl;
 }
 cout<<"Initial "<<rows.size()<<", final "<<count<<endl;
 assert(rows.size()==(::r==3?1427:5939));
 assert(count==(::r==3?14:313));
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
int main(int argc,char**argv){
 d=2;r=argc>1&&string(argv[1])=="4"?2:3;n=64;w=r==3?8:4;R[0]={0,r};
 for(int i=0;i<=3;i++)for(int k=0;k<=3;k++)if(tri(i,k,r))V.push_back({i,k});
 get_rows(1);
 uv_six::scan();
}
