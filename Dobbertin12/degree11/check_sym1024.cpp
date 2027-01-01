// All quadratic corrections in the symmetric weight-46 case.
// Compile with g++ -std=c++17 -O3 -march=native, assertions enabled.
#include <bits/stdc++.h>
using namespace std;

int wt(int x){return __builtin_popcount(x);}
int id(int i,int j){return i*(i-1)/2+j;} // i>j
int edge(int g,int i,int j){return g>>id(max(i,j),min(i,j))&1;}

// Smallest adjacency mask among orders with nondecreasing degree.
int canon(int a,int n){
  int d[8]={};
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(edge(a,i,j)){d[i]++;d[j]++;}
  int s[8];
  copy(d,d+n,s);
  sort(s,s+n);
  int v[8],best=INT_MAX;
  auto visit=[&](auto&& visit,int i,int used,int g)->void{
    if(g>=best)return;
    if(i==n){best=g;return;}
    for(int b=0;b<n;b++)if(!(used>>b&1)&&s[i]==d[b]){
      int h=g;
      for(int j=0;j<i;j++)h|=edge(a,b,v[j])<<id(i,j);
      v[i]=b;
      visit(visit,i+1,used|(1<<b),h);
    }
  };
  visit(visit,0,0,0);
  return best;
}

set<int> graphs(){
  set<int> reps={0};
  for(int n=2;n<=8;n++){
    set<int> next;
    for(int b:reps)for(int c=0;c<1<<(n-1);c++)
      next.insert(canon(b|(c<<id(n-1,0)),n));
    swap(reps,next);
  }
  assert(reps.size()==12346);
  return reps;
}

void transform(int *v){
  for(int i=1;i<256;i*=2)for(int j=0;j<256;j+=2*i)for(int k=0;k<i;k++){
    int x=v[j+k],y=v[j+k+i];
    v[j+k]=x+y;
    v[j+k+i]=x-y;
  }
}

int main(){
  int Q[256];
  for(int x=0;x<256;x++)Q[x]=(wt(x)&2)?-1:1;
  transform(Q);
  for(int q:Q)assert(abs(q)==16);
  int count=0,low=INT_MAX;
  for(int g:graphs()){
    int X[256],Y[256];
    for(int x=0;x<256;x++){
      int b=wt(x)<=2||wt(x)>=7;
      for(int i=1;i<8;i++)if(x>>i&1)
        b^=__builtin_parity((g>>id(i,0))&((1<<i)-1)&x);
      X[x]=1-2*b;
      Y[x]=(wt(x)&2)?-X[x]:X[x];
    }
    transform(X);
    transform(Y);
    int order[256];
    iota(order,order+256,0);
    sort(order,order+256,[&](int i,int j){return abs(Y[i])>abs(Y[j]);});
    for(int u=0;u<256;u++)for(int v:order){
      if(abs(X[u])+abs(Y[v])<2*(120-2*36))break;
      for(int z:{-1,1}){
        // A has affine slope u after removing B and g.
        // K has affine slope u xor v after removing e2, and sign constant z.
        int k=128-z*Q[u^v]/2;
        int e=(256-k-abs(X[u]+z*Y[v])/2)/2;
        if(e>36)continue;
        count++;
        int c0=0,c1=0;
        for(int j=0;j<256;j++){
          int t=abs(X[j]-z*Y[j^u^v])/4;
          c0+=t+max(0,t-8);
          c1+=abs(X[j]+z*Y[j^u^v])/2;
        }
        int price=56*46+14*k+28*e+240+max(0,18*k-c0)+max(0,18*(256-k)-c1);
        low=min(low,price);
      }
    }
  }
  assert(count==105840 && low==6648 && low>6256);
  cout<<"Symmetric 46, graphs 12346, cases through 36 errors "<<count
      <<", minimum price "<<low<<"\n";
}
