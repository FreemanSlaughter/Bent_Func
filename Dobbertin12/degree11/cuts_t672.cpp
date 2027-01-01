// Inactive cuts for the models at 672, see high_t672.md. Copy of high640cuts.cpp with the weight changed.
#include<bits/stdc++.h>
using namespace std;
int main(int argc,char**argv){
 int d,n,m,T[2048]={};
 cin>>d>>n;
 int N=1<<d;
 for(int j=0;j<n;j++){
  cin>>m;
  for(int x=0;x<N;x++)T[x]^=(x&m)==m;
 }
 int H[2048];
 copy(T,T+N,H);
 for(int i=1;i<N;i*=2)for(int a=0;a<N;a++)if(!(a&i)){
  int s=H[a],t=H[a^i];H[a]=s+t;H[a^i]=s-t;
 }
 int weight=argc>1?atoi(argv[1]):672;
 assert(H[0]*2048==weight*N);
 int cnt=0,k=0;
 for(int a=1;a<N;a++)for(int b=a+1;b<N;b++)if((a^b)>b)
 for(int c=b+1;c<N;c++)if(min({a^c,b^c,a^b^c})>c){
  k++;
  int h[8]={H[0],H[a],H[b],H[a^b],H[c],H[a^c],H[b^c],H[a^b^c]};
  int sum=0;for(int j=1;j<8;j++)sum+=abs(h[j]);
  if(sum<h[0])continue;
  for(int i=1;i<8;i*=2)for(int x=0;x<8;x++)if(!(x&i)){
   int s=h[x],t=h[x^i];h[x]=s+t;h[x^i]=s-t;
  }
  for(int x=0;x<8;x++)if(!h[x]){
   cout<<a<<' '<<b<<' '<<c<<' '<<x<<'\n';cnt++;
  }
 }
 cerr<<k<<' '<<cnt<<endl;
}
