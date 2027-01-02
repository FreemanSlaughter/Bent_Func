#include <bits/stdc++.h>
using namespace std;using U=uint64_t; U X[32768],V[64];
int main(){
 for(int i=0;i<64;i++){
  int m=0,n=0;
  for(int j=0;j<6;j++)for(int k=0;k<j;k++)m|=(i>>j&i>>k&1)<<(n++);
  for(int j=0;j<64;j++)if(__builtin_parity(j&i))V[j]|=1ull<<i;
  for(int j=0;j<32768;j++)if(__builtin_parity(j&m))X[j]|=1ull<<i;
 }
 for(int z:{0,1}){
  U v[4]={},q[4]={};int a;
  for(U*w:{v,q})for(int j=0;j<256;j++){cin>>a;w[j/64]|=U(a)<<(j%64);}
  for(int g=0;g<32768;g++){
    int vv[4][64],mn[4]={},b[4][64],t=0;
    for(int j=0;j<4;j++){
     mn[j]=64;
     for(int k=0;k<64;k++){
      int c=__builtin_popcountll((v[j]^X[g]^V[k])&~q[j]),d=__builtin_popcountll(~q[j])-c;
      vv[j][k]=min(c,d);mn[j]=min(mn[j],vv[j][k]);b[j][k]=c>d;
     }t+=mn[j];
    }
    if(t<=22)for(int i=0;i<64;i++)if(vv[0][i]+t-mn[0]<=22)
    for(int j=0;j<64;j++)if(vv[0][i]+vv[1][j]+mn[2]+mn[3]<=22)
    for(int k=0;k<64;k++){
     int l=i^j^k,w=vv[0][i]+vv[1][j]+vv[2][k]+vv[3][l];
     if(w<=22){int ks[4]={i,j,k,l}; for(int r=0;r<4;r++)assert(w+__builtin_popcountll(~q[r])-2*vv[r][ks[r]]>21);}
     if(w<=22)cout<<z<<" "<<w<<" "<<g<<" "<<i<<" "<<j<<" "<<k<<" "<<l<<" "<<b[0][i]+2*b[1][j]+4*b[2][k]+8*b[3][l]<<endl;
    }
  }
 }
}
