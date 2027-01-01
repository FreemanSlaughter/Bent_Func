// See free384.md. Use assertions and 32-bit int or wider.
#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int S[64],L[64],Q[16],g[64],ell[16],pay[16],base[16],lev[2],w[2][64];
int q2(int x,int r,int dim){
 int j=0,k=0;
 for(int a=0;a<dim;a++)for(int b=0;b<a;b++)j^=(x>>a)&(x>>b)&(r>>k++);
 return j&1;
}
int gmask,sl[16],cap,n,thr,rankr;
long long ct[20];
int even[2],circuit,ch[16][2];
#include "free384.hpp"
#include "scalar384.hpp"
int allowance;
bool large;
void test(int E,int t){
 int x=0;
 for(int i=0;i<16;i++)if(t>>i&1)x^=i+16;
 if(x|| (t&1))return; // toggle Q
 ct[3]++;
 Vec ev{},od{};
 for(int i=0;i<1024;i++){
    int y=i/64,e=i%64;
    int D=S[e]^g[e]^dot(e,sl[y])^((t>>y)&1);
    if(ell[y]==L[e])ev[i]=Q[y]*(1-2*(D^(y==0)));
    else od[i]=(1-Q[y])*(1-2*D);
 }
 int u=(n+384-(lev[0]==lev[1]?448+128*lev[0]:512))/2;
 int charge=64*u-4*fw(ev.data());
 int lim=32*(allowance-6*penalty-7*E-36);
 if(charge>lim){ct[11]++;return;}
 fw(od.data());int odd=36*(n-u);
 for(int v:od)odd-=abs(v);
 if(charge+4*odd>lim){ct[12]++;return;}
 int j=trial(t,large?10:6);
 if(!j){
    for(int y=0;y<16;y++)if(Q[y]){
      if(price(y,t,0,96)){ct[6]++;continue;}
      cout<<"fail "<<n<<" "<<rankr<<" "<<gmask<<" "<<t<<" "<<E;
    for(int b:{0,1,2,4,8})cout<<" "<<sl[b];cout<<endl;ct[5]++;break;
    }
 }else ct[4]++;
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

 for(int y=0;y<16;y++){
   base[y]=w[ell[y]][sl[y]];
   ch[y][0]=0;
   for(int e=0;e<64;e++)if(ell[y]==L[e]){
     int d=S[e]^g[e]^dot(e,sl[y]);

     ch[y][0]+=d;
   }
   ch[y][1]=36-8*ell[y]-ch[y][0];
   price+=pay[y]*base[y];
 }
 if(price>cap)return;
 ct[1]++;
 thr=cap;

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
      for(int k=0;k<8;k++)a[k]=w[lev[t]][i^V[k%size]];
      sort(a,a+8);
      for(int k=0;k<(t?4:6);k++)z+=a[k];
      cs[t].push_back({z,i});
   }
 }
 for(auto [val0,b0]:cs[0])for(auto [val1,b1]:cs[1]){
    if(val0+val1>cap)continue;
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
 cap=large?25:(sw?(a?114:93):(a?100:97));
 penalty=large?0:45;
 allowance=(152*n+63232-112*548-16*m-96*384)/32;
 cout<<"Case "<<n<<" "<<m<<" cap "<<cap<<endl;
 for(int i=0;i<16;i++){
   int s=__builtin_popcount(i);Q[i]=s==0||s>=3;
   pay[i]=1-Q[i];circuit|=Q[i]<<i;
   lev[i%2]=ell[i]=a^(sw&(i&1));
 }
 for(int e=0;e<64;e++){
   int s=__builtin_popcount(e);S[e]=(s==0||s>=5);L[e]=1^((s/2)&1);
 }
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
   assert(!ct[5]);
   assert(ct[3]==ct[4]+ct[11]+ct[12]+ct[6]/6);
   cout<<rankr<<": ";for(int i:{3,11,12,4,6,5})cout<<ct[i]<<" ";cout<<endl;
 }
}
int main(int argc,char**argv){
 init();
 for(int i=0;i<5;i++)if(argc==1||atoi(argv[1])==i){
   large=i==4;
   run(i%2,i==2||i==3);
 }
}
