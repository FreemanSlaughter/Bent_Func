// Direct Walsh tests in the original coordinate system.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <cassert>
#include <iostream>
#include <cstdint>
#include <cstdlib>
using namespace std;
using U=uint64_t;
const int J=256;
U masks[10][64][J],base[J],unit[14][J];
int freq[]={0,1,3,5,9,17,33,65,129,7,11,13,15,23,27,29,43,127,16383};
constexpr int N=sizeof(freq)/sizeof(int);
U fmask[N][J];
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 for(auto &u:base)cin>>u;
 for(int i=0;i<10;i++)for(int j=1;j<64;j*=2){
   auto m=masks[i][j];for(int k=0;k<J;k++)cin>>m[k];
   for(int l=1;l<j;l++)for(int k=0;k<J;k++)masks[i][l+j][k]=m[k]^masks[i][l][k];
 }
 assert(cin);
 for(int i=0;i<N;i++)for(int x=0;x<16384;x++)
  if(__builtin_parity(x&freq[i]))fmask[i][x/64]^=U(1)<<(x%64);
 U totals[N+1]={};
 string id;
 while(cin>>id && id!="counts"){
   U x=stoull(id),t[J];
   for(int j=0;j<J;j++)t[j]=base[j];
   for(int i=0;i<10;i++){
     auto m=masks[i][(x>>(6*i))&63];
     for(int j=0;j<J;j++)t[j]^=m[j];
   }
   int i=0;
   ++totals[0];
   for(;i<N;i++){
     int w=0;
     for(int j=0;j<J;j++)w+=__builtin_popcountll(t[j]^fmask[i][j]);
     if(abs(16384-2*w)!=128)break;
     ++totals[i+1];
   }
   if(i==N)cout<<"Check "<<id<<endl;
 }
 U a,b,c,d;cin>>a>>b>>c>>d;
 assert(cin && id=="counts" && a==(1u<<25) && d==totals[0]);
 cout<<a<<" "<<b<<" "<<c;
 for(auto t:totals)cout<<" "<<t;
 cout<<endl;
}
