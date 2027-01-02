// Quadratic fibre test on row 3, extending h80_ff704.cpp. See fibres_high728.md.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using U = __uint128_t;
int pc(int n){return __builtin_popcount(n);}
struct Row {
    // 240 coefficient bits and one right-hand side, at most.
    U a=0,b=0;
    void flip(int j){
        if(j>=128)b^=U(1)<<(j-128);
        else a^=U(1)<<j;
    }
    int lead() const {
        if(a)return uint64_t(a)?__builtin_ctzll(a):64+__builtin_ctzll(a>>64);
        if(b)return uint64_t(b)?128+__builtin_ctzll(b):192+__builtin_ctzll(b>>64);
        return 256;
    }
    void add(Row x){a^=x.a;b^=x.b;}
};
int f[128],order[128];
vector<Row> equations[128];
Row base[256];
int piv[256],n,nvar;
long long nodes;
bool possible(int depth,int budget){
    ++nodes;
    if(depth==128)return true;
    int saved=n, x=order[depth];
    bool ok=true;
    for(Row v:equations[x]){
        int a;
        while((a=v.lead())!=256){
            if(a==nvar){ok=false;break;}
            if(base[a].lead()!=256)v.add(base[a]);
            else{base[a]=v;piv[n++]=a;break;}
        }
        if(!ok)break;
    }
    if(ok&&possible(depth+1,budget))return true;
    if(ok&&saved==n)return false;
    while(n>saved)base[piv[--n]]=Row{};
    int cost=f[x]?1:2;
    return budget>=cost&&possible(depth+1,budget-cost);
}
int main(){
 string line;int id=0;
 while(getline(cin,line)){
   int i=id++;
   if(i!=3)continue;
   istringstream in(line);int T[2048]={},u;in>>u;
   int mask=420,Y[]={4,32,128,256};
   vector<int> own;
   while(in>>u){
      assert(pc(u&mask)<=1); own.push_back(u);
      for(int v=0;v<2048;v++)T[v]^=(u&v)==u;
   }
   int forbidden[16]={};int vars[16][2048];nvar=0;
   for(int a=0;a<4;a++){
      for(int q=1;q<2048;q*=2)if(!(mask&q)){
         int cand=(mask^Y[a])|q;
         bool ok=true;for(int x:own)if(pc(x&cand)>1)ok=false;
         if(ok){
            cout<<"Replacement "<<cand<<'\n';
            for(int j=0;j<16;j++)if(!(j>>a&1))forbidden[j]|=q;
         }
      }
   }
   for(int j=0;j<16;j++)if(pc(j)==2)for(int b=0;b<2048;b++)if(!(b&(mask|forbidden[j]))&&pc(b)<=2)vars[j][b]=nvar++;
   int at=0;
   for(int x=0;x<2048;x++)if(!(x&mask)){
      int t=at++;f[t]=0;
      for(int j=0;j<4;j++)f[t]|=(T[x]^T[x^Y[j]])<<j;
      if(!f[t]&&T[x]){equations[t].clear();continue;}
      equations[t].clear();
      for(int h=0;h<16;h++)if(pc(h)==2+bool(f[t])){
         Row r;
         for(int j=0;j<16;j++)if(pc(j)==2&&((f[t]==0&&j==h)||(f[t]&&(j&h)==j&&((j^h)&f[t])))){
             for(int b=x;;b=(b-1)&x){if(!(b&forbidden[j])&&pc(b)<=2)r.flip(vars[j][b]);if(!b)break;}
             if((j&f[t])==j)r.flip(nvar);
         }
         equations[t].push_back(r);
      }
   }
   n=nodes=0;fill(base,base+256,Row{});
   iota(order,order+128,0);
   stable_sort(order,order+128,[](int a,int b){return (!f[a])>(!f[b]);});
   int b=12;
   cout<<i<<" vars "<<nvar<<flush;
   assert(nvar==133);bool ok=possible(0,b);assert(!ok);
   cout<<" ok "<<ok<<" nodes "<<nodes<<endl;
 }
}
