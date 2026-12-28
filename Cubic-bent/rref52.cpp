#include <array>
#include <vector>
#include <string>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
using namespace std;
#ifndef H
#define H 7
#endif
constexpr int N=2*H, lim=1<<N;
int tensor[N][N], omega[lim], contraction[lim][N];
int parity(int x){return __builtin_parity(x);}
int bit(int x){return __builtin_ctz(x);}
int rb(int i){return 1<<(N-1-i);}
void setup(){
 for(int a=1;a<lim;a++){
    int low=bit(a);omega[a]=omega[a&(a-1)]^rb(low);
    for(int i=0;i<N;i++) contraction[a][i]=contraction[a&(a-1)][i]^tensor[low][i];
 }
}
int contract(int a,int b){
 int r=0;for(;b;b&=b-1)r^=contraction[a][bit(b)];return r;
}
int rk(int a){
 int rows[N]={};int r=0;
 for(int i=0;i<N;i++){
   int x=contraction[a][i];
   while(x&&rows[bit(x)])x^=rows[bit(x)];
   if(x){rows[bit(x)]=x;r++;}
 }
 return r;
}
struct Lin{
 int rows[N]={};
 void insert(int x){while(x&&rows[bit(x)])x^=rows[bit(x)];if(x)rows[bit(x)]=x;}
 int kernel(int valid,int *out){
   int d=0;
   for(int j=0;j<N;j++) if((valid>>j&1)&&!rows[j]){
      int x=1<<j;
      for(int k=j-1;k>=0;k--)if(rows[k]&&parity(rows[k]&x))x|=1<<k;
      out[d++]=x;
   }
   return d;
 }
};
long long nodes[H+1],found;
int basis[H],pivs[H];
bool extend(int k,int allowed){
 nodes[k]++;
 if(k==H){found++;return true;}
 int p=pivs[k],slot=1<<p,valid=allowed|slot;
 Lin lin;
 for(int i=0;i<k;i++){
   lin.insert(omega[basis[i]]&valid);
   for(int j=0;j<i;j++)lin.insert(contract(basis[i],basis[j])&valid);
 }
 int out[N];int d=lin.kernel(valid,out);
 int pos=-1;
 for(int j=0;j<d;j++)if(out[j]&slot){pos=j;break;}
 if(pos<0)return false;
 swap(out[d-1],out[pos]);
 for(int j=0;j<d-1;j++)if(out[j]&slot)out[j]^=out[d-1];
 int v=out[d-1];
 for(int i=0;i<(1<<(d-1));i++){
    if(i)v^=out[bit(i)];
    basis[k]=v;
    int next=allowed;
    if(k+1<H)for(int x=pivs[k+1]+1;x<p;x++)next|=1<<x;
    if(extend(k+1,next))return true;
 }
 return false;
}
bool search(){
 for(int mask=0;mask<1<<H;mask++){
   int j=0,init=0;
   for(int p=N-1;p>=0;p--)if(((mask>>min(p,N-1-p))&1)==(p>=H))pivs[j++]=p;else if(!j)init|=1<<p;
   if(extend(0,init))return true;
 }
 return false;
}
void randomize(uint64_t seed){
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)tensor[i][j]=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int k=j+1;k<N;k++){
    seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;
    if(seed&1){
       tensor[i][j]|=1<<k;tensor[j][i]|=1<<k;tensor[i][k]|=1<<j;
       tensor[k][i]|=1<<j;tensor[j][k]|=1<<i;tensor[k][j]|=1<<i;
    }
 }
}
int main(int argc,char**argv){
 for(int s=1;s<argc;s++){
   int seed=atoi(argv[s]);randomize(seed);setup();fill_n(nodes,H+1,0);found=0;
   int ranks[N+1]={};
   for(int a=1;a<lim;a++)ranks[rk(a)]++;
   printf("seed %d rank spectrum",seed);
   for(int i=0;i<=N;i++)if(ranks[i])printf(" %d:%d",i,ranks[i]);
   printf(" found %d",int(search()));
   if(found){printf(" on");for(int b:basis)printf(" %d",b);}
   printf(" nodes");
   for(long long c:nodes)printf(" %lld",c);
   printf("\n");fflush(stdout);
 }
}
