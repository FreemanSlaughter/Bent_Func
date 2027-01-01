// Compute rank distance modulo contraction and the quartic costs of flat restrictions.
#include <bits/stdc++.h>
using namespace std;
using L=uint64_t;
struct Flat {int v[7], M[4][7]={};};
int polar_rank(int *x,int n){
 int M[9]={},r=0;
 for(int i=0;i<n;i++){
  int y=x[i];
  while(y){
   int j=__builtin_ctz(y);
   if(!M[j]){M[j]=y;r++;break;}
   y^=M[j];
  }
 }
 return r;
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int n,m,p;
 cin>>n;int pv[512]={};
 for(int i=0;i<n;i++){
  int t;cin>>t;
  for(int j=0;j<512;j++)pv[j]^=(j&t)==t;
 }
 cin>>n;
 vector<L> shift(n);
 for(auto &x:shift)cin>>x;
 cin>>m;vector<vector<Flat>> groups(m);
 for(auto&F:groups){
  cin>>p;F.resize(p);
  for(auto&f:F){
   for(auto&u:f.v)cin>>u;
   for(int a=0;a<4;a++){
    int t;cin>>t;
    for(int b=0;b<7;b++)for(int c=0;c<7;c++){
     int i=f.v[b],j=f.v[c];
     f.M[a][b]|=(pv[t]^pv[t^i]^pv[t^j]^pv[t^i^j])<<c;
    }
   }
  }
 }
 int pairs[36]={},ind=0;
 for(int i=0;i<512;i++)if(__builtin_popcount(i)==2)pairs[ind++]=i;
 auto polar=[&](L q,int *M){
  for(L t=q;t;t&=t-1){
   int a=pairs[__builtin_ctzll(t)];
   M[__builtin_ctz(a)]^=a&(a-1);
   M[__builtin_ctz(a&(a-1))]^=a&(-a);
  }
 };
 L q;
 while(cin>>q){
  int best=9,M[9]={};
  for(L t:shift){
   int R[9]={};polar(q^t,R);
   best=min(best,polar_rank(R,9));
  }
  polar(q,M);cout<<q<<" "<<best/2;
  for(auto&F:groups){
   int hist[9]={};
   for(auto&f:F){
    int R[7]={},X[7]={},cost=0;
    for(int b=0;b<7;b++){
     int t=0;
     for(int u=f.v[b];u;u&=u-1)t^=M[__builtin_ctz(u)];
     for(int c=0;c<7;c++)R[b]|=__builtin_parity(t&f.v[c])<<c;
    }
    for(int a=0;a<4;a++){
     for(int u=0;u<7;u++)X[u]=R[u]^f.M[a][u];
     cost+=max(0,polar_rank(X,7)/2-1);
    }
    hist[cost]++;
   }
   for(int t:hist)cout<<" "<<t;
  }
  cout<<"\n";
 }
}
