// Weight 1024, variation dimension three. See bal3.md for the comparison.
#include<bits/stdc++.h>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main upstream
#include "check_balvar8.cpp"
#undef main
#pragma GCC diagnostic pop
namespace plane3{
using TS=array<int,8>;
constexpr int N=1024;
int q,C,mon[10],idx[32],h[N],wg[N][N],rad[N][32];
int pc(int x){return __builtin_popcount(x);}
int ls(int x){return __builtin_ctz(x);}
int low(int x){return x&-x;}
int iweight(int x){return 16-(16>>h[x]);}
int type5(int x){return h[x]*3+h[x^q];}
int image(int p,int d){int r=0;while(p){int m=mon[ls(p)];p&=p-1;int a=low(m),b=m^a;if(d&a)r^=b;if(d&b)r^=a;}return r;}
vector<pair<int,int>> orbits(){
 int count=0;for(int i=0;i<32;i++)if(pc(i)==2)mon[count]=i,idx[i]=count++;
 q=1<<idx[3];if(::r==2)q^=1<<idx[12];
 C=::r==2?16:0;
 vector<vector<int>> gen;
 for(int i=1;i<32;i++){
   int x=image(q,i);
   if(!x && pc(i)>1)continue;
   vector<int> v;
   if(x)v.push_back(x);
   else for(int b=1;b<32;b*=2)if(b!=i)v.push_back(b);
   for(int y:v){
    vector<int> a(N);
    for(int p=1;p<N;p++){
      int m=mon[ls(p)],x1=low(m),x2=m^x1;
      int l=x1^((i&x1)?y:0),k=x2^((i&x2)?y:0);
      a[p]=a[p&(p-1)];
      for(int w=l;w;w&=w-1)for(int t=k;t;t&=t-1)if(low(t)!=low(w))a[p]^=1<<idx[low(w)^low(t)];
    }
    assert(a[q]==q);gen.push_back(a);
   }
 }
 for(int p=0;p<N;p++){
  int ct=0;for(int v=0;v<32;v++){rad[p][v]=image(p,v);if(!rad[p][v])ct++;}
  h[p]=(5-ls(ct))/2;
  for(int k=0;k<N;k++){
    wg[p][k]=0;
    for(int a=p;a;a&=a-1)for(int b=k;b;b&=b-1){
     int c=mon[ls(a)],d=mon[ls(b)];
     if(!(c&d))wg[p][k]^=31^c^d;
    }
  }
 }
 vector<int> seen(N*N),stack;
 vector<pair<int,int>> out;
 for(int x=0;x<N*N;x++)if(!seen[x]){
   out.emplace_back(x/N,x%N);seen[x]=1;stack.push_back(x);
   while(!stack.empty()){
    int y=stack.back();stack.pop_back();
    for(auto &a:gen){
      int z=N*a[y/N]+a[y%N];if(!seen[z])seen[z]=1,stack.push_back(z);
    }
   }
 }
 return out;
}
int bound_d(int L,int D){
 if(!D)return 0;
 if(!L)return 2;
 if(h[L]==1&&rad[L][D])return 1;
 return 0;
}
constexpr int cutoff=3128*18;
struct Row{int j,f,score,dim;};
map<int,Row> old,known;
int code(TS z){int v=0;for(int i=1;i<8;i++)v=v*9+type5(z[i]);return v;}
void ranks(int a){
 if(a<8){
  for(pairr p:V){
   R[a]=p;bool good=true;for(int b=1;b<a;b++)if((a^b)<a&&!ok(a,b,a^b))good=false;
   if(good)ranks(a+1);
  }
  return;
 }
 init();
 int j=jbound(255),f=fbound(255);
 if(j+f+puv(15)>cutoff)return;
 int k=0;for(int i=1;i<8;i++)k=k*9+3*I(i)+K(i);
 old[k]={j,f,j+f+puv(15),dim};
}
bool valid(int x,int i){return x==16||(x==16-(16>>i))||(x==16+(16>>i));}
int sub(TS z,int a,int c0,bool high){
 int P=z[1]^((a&2)?q:0),R=z[2]^((a&1)?q:0);
 int i=h[P],j=h[R],k=h[P^R];
 int L=0;for(int b=4;b<8;b++)L+=32*((1<<h[z[b]])+(a?(1<<h[z[b]^q]):0));
 int B=128*((1<<h[z[4]])+(a?(1<<h[z[4]^q]):0));
 int best=99999;
 for(int x=0;x<=32;x+=4)if(valid(x,i))
 for(int y=0;y<=32;y+=4)if(valid(y,j))
 for(int w=0;w<=32;w+=4)if(valid(w,k)&&tri(x,y,w)&&x+y+w<=64){
   int s=32-(x+y+w)/2;
   int e=s==32&& (C^wg[q][z[4]])?2:0;
   int M=max((a?18:16)*s-L,18*s-B-(a?0:64));
   int v=c0;
   if(high&&(!x||!y||!w||x==32||y==32||w==32||(!i&&!j)))v=max(v,4);
   best=min(best,126*(32-s)+max(252*e+126*v,112*v+7*M));
 }
 return best;
}
int proj[4][N];
vector<int> vals[4];
void projections(){
 for(int L=0;L<4;L++){
  vals[L].clear();
  for(int x=0;x<N;x++){
   int y=x;
   if(L){
    int b=low(L);y=0;
    for(int t=x;t;t=t&(t-1)){
     int m=mon[ls(t)];
     if(!(m&b))y^=low(t);
     else if(L==3&&m!=3)y^=1<<idx[m^3];
    }
   }
   proj[L][x]=y;
   if(y==x&&(L||!(x&low(q))))vals[L].push_back(x);
  }
  if(L&&r==1)assert(!proj[L][q]);
 }
}
struct Ext{int p,t,j;};
int joint(TS z,int j,int j0,int pf){
 vector<Ext> v[3];
 for(int a=1;a<=3;a++){
   int i=h[z[a]],k=h[z[a]^q];
   for(int e:{i+1,i+2})for(int f:{k+1,k+2})if(e+f>=4)
   for(int u:{0,64>>e,-(64>>e)})for(int w:{0,64>>f,-(64>>f)})
     v[a-1].push_back({64-u-w,64-u+w,e>i+1?63*(16-iweight(z[a])):0});
 }
 int best=100000;
 for(auto a:v[0])for(auto b:v[1])for(auto c:v[2]){
  if(!tri(a.p,b.p,c.p)||!tri(a.t,b.t,c.t))continue;
  int p=(a.p+b.p+c.p)/2,t=128-(a.t+b.t+c.t)/2;
  if(p>128||t<0)continue;
  int pp=16*504+126*p+9*ach(t);
  best=min(best,max(j,j0+a.j+b.j+c.j)+max(pf,pp));
 }
 return best;
}
bool viable(TS z,Row g){
 int P=z[1],Y=z[2],S=z[4];
 int tot=0,j=0;
 for(int a=1;a<8;a++){
  int D=C^((a&4)?wg[P][Y]:(a&1)?wg[Y][S]:wg[P][S]);
  tot+=iweight(z[a]);
  j+=8*504+iweight(z[a])*126+bound_d(z[a],D)*252;
 }
 int j0=j+63*tot; j+=max(63*tot,504*(C?2:0));
 j=max(j,g.j);
 int v[4],p[4],c0=0,c1=0,B=0;
 for(int a=0;a<4;a++){
  int D=wg[P^((a&2)?q:0)][Y^((a&1)?q:0)];
  v[a]=D?2:0;p[a]=(C^D^wg[q][S])?2:0;
  c0+=v[a];c1+=p[a];B+=1<<h[z[4+a]];
 }
 int ad=7*(7*128-128*B);
 int pf=g.f-max(ad,0),paired=max(252*c1,108*c1+ad);
 if(j+pf+paired+108*c0>cutoff)return false;
 int f0=16*504,fc=16*504;
 for(int a=0;a<4;a++){
  f0+=sub(z,a,v[a],false);fc+=sub(z,a,v[a],true);
 }
 pf=max(pf,f0-108*c0);
 if(j+pf+paired+108*c0>cutoff)return false;
 pf=joint(z,j,j0,pf)-j;
 if(j+pf+paired+108*c0>cutoff)return false;
 if(j+max(fc,pf+108*c0)+max(paired,126*16)<=cutoff)return true;
 for(int L=0;L<=(r==1?3:0);L++){
  int X=proj[L][P],R=proj[L][Y],T=proj[L][S],Q=proj[L][q];
  bool nonzero=(X&&X!=Q)||(R&&R!=Q);
  for(int H:vals[L]){
   int b=0,c=0;
   for(int a=0;a<4;a++){
    int Z=T^H^((a&1)?0:X)^((a&2)?0:R);
    b+=max(2*p[a],min(iweight(Z),iweight(Z^Q)));
    int U=X^((a&2)?Q:0),W=R^((a&1)?Q:0);
    auto count=[&](int F){return (iweight(F)+iweight(F^U)+iweight(F^W)+iweight(F^U^W)-32)/2;};
    c+=max(v[a],min(count(H),count(H^Q)));
   }
   if(nonzero)b=max(b,16);
   if(j+pf+max(paired,126*b)+108*c<=cutoff)return true;
  }
 }
 return false;
}
vector<int> orbit(int t){
 TS a={};
 for(int i=7;i>=1;i--)a[i]=t%9,t/=9;
 vector<int> v;
 for(int i=1;i<=3;i++)for(int k=1;k<=3;k++)if(i!=k)for(int l=4;l<=7;l++){
  int key=0;for(int s:{i,k,i^k,l,i^l,k^l,i^k^l})key=key*9+a[s];
  v.push_back(key);
 }
 return v;
}
void run(){
 V.clear();R[0]={0,r};w=(r==2?2:0);
 for(int i=0;i<=2;i++)for(int k=0;k<=2;k++)if(tri(i,k,r))V.push_back({i,k});
 old.clear();known.clear();ranks(1);auto pairs=orbits();projections();
 cerr<<"r="<<r<<" pairs="<<pairs.size()<<endl;
 for(auto [P,Y]:pairs)for(int S=0;S<N;S++){
  TS z={0,P,Y,P^Y,S,P^S,Y^S,P^Y^S};
  int t=code(z);
  if(old.count(t)&&!known.count(t)&&viable(z,old[t]))known[t]=old[t];
 }
 array<int,4> x={},y={},z={},o={};
 for(auto [k,g]:old)x[g.dim]++;
 for(auto [k,g]:known){
  y[g.dim]++;
  auto v=orbit(k);
  bool ok=true;for(int i:v)if(!known.count(i))ok=false;
  if(!ok)continue;
  z[g.dim]++;
  if(*min_element(v.begin(),v.end())!=k)continue;
  o[g.dim]++;
  TS a={};int t=k;for(int i=7;i>=1;i--)a[i]=t%9,t/=9;
  cout<<r<<" "<<g.dim;
  for(int i=1;i<=7;i++)cout<<" "<<a[i]/3<<a[i]%3;
  cout<<endl;
 }
 assert((r==1 && old.size()==3666 && accumulate(z.begin(),z.end(),0)==150 && accumulate(o.begin(),o.end(),0)==36) || (r==2 && old.size()==3383 && accumulate(z.begin(),z.end(),0)==78 && accumulate(o.begin(),o.end(),0)==18));
 for(auto v:{x,y,z,o}){
  int s=0;for(int i:v)cerr<<i<<" ",s+=i;
  cerr<<"total "<<s<<endl;
 }
}
}
int main(){d=3;n=32;for(r=1;r<=2;r++)plane3::run();}
