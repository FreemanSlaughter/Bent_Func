#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
// See joint384.md. All arithmetic used for exclusions is integral.
int S[64],L[64],Q[16],g[64],ell[16],pay[16],base[16],lev[2],w[2][64];
int q2(int x,int r,int dim){
 int j=0,k=0;
 for(int a=0;a<dim;a++)for(int b=0;b<a;b++)j^=(x>>a)&(x>>b)&(r>>k++);
 return j&1;
}
int gmask,sl[16],cap,n,thr,rankr;
long long ct[20];
int even[2],circuit,ch[16][2];
#include "joint384.hpp"
vector<int> patterns;
void test(int E,int t){
 int x=0;
 for(int i=0;i<16;i++)if(t>>i&1)x^=i+16;
 if(x)return;
 int par=__builtin_parity(t&circuit)^1;
 for(int marks:patterns){
    int a=marks?1:-1;
    int k=__builtin_popcount(marks);
    int v=E;
    for(int b=marks;b;b&=b-1){
      int y=__builtin_ctz(b);
      v+=448-8*ch[y][(t>>y)&1];
    }
    int d=even[par^(k&1)];
    if(v*32+d>cap)continue;
    ct[4+(a>=0)]++;
    Vec O{},U{},go{},gu{};
    for(int y=0;y<16;y++)for(int e=0;e<64;e++){
       int i=y*64+e,l=ell[y],m=L[e]^l;
       int D=S[e]^g[e]^dot(e,sl[y])^((t>>y)&1);
       if(!m&&Q[y]){
         U[i]=1-2*(D^(y==0&&!(k&1)));
         gu[i]=36-8*D;
       }
       if(m&&!Q[y]){
         O[i]=1-2*(D^(1&(marks>>y)));go[i]=36-8*(1&(marks>>y));
       }
    }
    int lim=cap-32*v;
    Vec tmp=O;fw(tmp.data());
    int val=0;
    for(int i=0;i<1024;i++)val+=go[i]-abs(tmp[i]);
    int o=max(0,4*val);
    if(d+o>lim)continue;
    ct[6+(a>=0)]++;
    d=dual(U,gu,16,lim-o);
    if(d+o>lim)continue;
    o=dual(O,go,0,lim-d);
    if(d+o>lim)continue;
    ct[8+(a>=0)]++;
    // No marked record may pass this point.
    assert(!marks);
    for(int j=0;j<16;j++)if(Q[j]){
        bool proved=price(j,t,0,100);
        if(!proved){cout<<"FAIL "<<n<<" "<<gmask<<" "<<t<<" "<<j<<endl;abort();}
        ct[10]++;
    }
 }
}
void dfs(int y,int E,int t){
 if(E>thr)return;
 if(y==16){test(E,t);return;}
 for(int b:{0,1})dfs(y+1,E+pay[y]*(ch[y][b]-base[y]),t|(b<<y));
}
void slopes(){
 for(int i=0;i<16;i++)if(Q[i])for(int j=0;j<i;j++)if(Q[j]&&ell[i]==ell[j]&&sl[i]<sl[j])return;
 ct[0]++;
 int price=0;
 Vec U{};
 for(int y=0;y<16;y++){
   base[y]=w[ell[y]][sl[y]];
   ch[y][0]=0;
   for(int e=0;e<64;e++)if(ell[y]==L[e]){
     int d=S[e]^g[e]^dot(e,sl[y]);
     if(Q[y])U[y*64+e]=1-2*d;
     ch[y][0]+=d;
   }
   ch[y][1]=36-8*ell[y]-ch[y][0];
   price+=pay[y]*base[y];
 }
 if(price*32+1536>cap)return;
 ct[1]++;
 for(int b=0;b<2;b++){
    Vec v=U;if(b)for(int i=0;i<64;i++)v[i]=-v[i];
    even[b]=64*((n+384-(lev[0]==lev[1]?448+128*lev[0]:512))/2)-4*fw(v.data());
    assert(even[b]>=1536);
 }
 thr=(cap-min(even[0],even[1]))/32;
 if(price>thr)return;
 ct[2]++;
 dfs(0,price,0);
}
using sp=array<int,8>;
void process(sp V){
 int r=rankr,size=1<<r;
 vector<pair<int,int>> cs[2];
 for(int i=0;i<64;i++){
   bool ok=true;for(int j=0;j<size;j++)if((V[j]^i)<i)ok=false;
   if(!ok)continue;
   for(int t=0;t<2;t++){
      int a[8],z=0;
      for(int k=0;k<8;k++)z+=6*(a[k]=w[lev[t]][i^V[k%size]]);
      sort(a,a+8);
      for(int k=0;k<(t?4:6);k++)z+=a[k];
      cs[t].push_back({z,i});
   }
 }
 for(auto [val0,b0]:cs[0])for(auto [val1,b1]:cs[1]){
    if((val0+val1)*32+1536>cap)continue;
    for(int code=0;code<size*size*size;code++){
       sp map{};int mask=0;
       for(int k=0;k<8;k++){
          int id=0;
          for(int t=0;t<3;t++)if(k>>t&1)id^=(code>>(r*t))&(size-1);
          mask|=1<<id;map[k]=V[id];
       }
       if(mask+1!=(1<<size))continue;
       for(int a=0;a<size;a++)for(int b=0;b<size;b++){
          for(int i=0;i<8;i++)sl[2*i]=b0^V[a]^map[i],sl[2*i+1]=b1^V[b]^map[i];
          slopes();
       }
    }
 }
}
void spaces(int r,int start,sp V){
 if(!r){process(V);return;}
 int j=1<<(rankr-r);
 for(int a=start;a<64;a++){
   bool ok=true;for(int i=1;i<j;i++)if((a^V[i])<a)ok=false;
   if(ok){for(int i=0;i<j;i++)V[i+j]=V[i]^a;spaces(r-1,a+1,V);}
 }
}
vector<int> reps(){
 vector<int> gs;
 bool seen[32768]{};
 for(int h=0;h<32768;h++)if(!seen[h]){
   gs.push_back(h);
   vector<int> q{h};seen[h]=true;
   while(q.size()){
     int m=q.back();q.pop_back();
     for(int i=0;i<6;i++){
       int a[6],z=0,j=0;
       for(int u=0;u<6;u++)a[u]=(i==u?63:1<<u);
       for(int u=0;u<6;u++)for(int v=0;v<u;v++){
         int b=q2(a[u],m,6)^q2(a[v],m,6)^q2(a[u]^a[v],m,6);
         z|=b<<(j++);
       }
       if(!seen[z]){q.push_back(z);seen[z]=true;}
     }
   }
 }
 return gs;
}
void run(int a,int sw){
 n=a?528:496;int m=sw?512:448+128*a;
 cap=152*n+63232-112*548-16*m-96*384;
 cout<<"Case "<<n<<" "<<m<<" cap "<<cap/32<<endl;
 for(int i=0;i<16;i++){
   int s=__builtin_popcount(i);Q[i]=s==0||s>=3;
   pay[i]=7-Q[i];circuit|=Q[i]<<i;
   lev[i%2]=ell[i]=a^(sw&(i&1));
 }
 for(int e=0;e<64;e++){
   int s=__builtin_popcount(e);S[e]=(s==0||s>=5);L[e]=1^((s/2)&1);
 }
 patterns.clear();
 // With at least three marks the ten ordinary rows alone cost 3*412.
 for(int mask=0;mask<65536;mask++)if(!(mask&circuit)&&__builtin_popcount(mask)<=2)
   patterns.push_back(mask);
 auto gs=reps();cout<<gs.size()<<" representatives\n";
 for(rankr=0;rankr<=3;rankr++){
   fill(ct,ct+20,0LL);
   for(int b:gs){
     gmask=b;
     for(int e=0;e<64;e++)g[e]=q2(e,b,6);
     for(int l:{0,1})for(int i=0;i<64;i++){
       int z=0;for(int e=0;e<64;e++)if(L[e]==l)z+=S[e]^g[e]^dot(i,e);
       w[l][i]=min(z,36-8*l-z);
     }
     spaces(rankr,1,{});
   }
   cout<<rankr<<": ";for(int i=0;i<11;i++)cout<<ct[i]<<" ";cout<<endl;
 }
}
int main(int argc,char**argv){
 init();
 for(int sw:{1,0})for(int b:{0,1})if(argc==1||2*sw+b==atoi(argv[1]))run(b,sw);
 cout<<"Least positive certificate slack (units of 1/16384) "<<least<<endl;
}
