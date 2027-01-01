// Signed tests on the ten labels outside L. Input from check_six448.py.
#include <bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int main(){
 vector<int> labels;
 for(int e=0;e<16;e++){
   int w=__builtin_popcount(e);
   if(w==1||w==2)labels.push_back(e);
 }
 assert(labels.size()==10);
 // Sign changes on these labels induced by characters and a global sign.
 vector<int> factors;
 for(int i=0;i<32;i++){
   int x=0;
   for(int j=0;j<10;j++)x|=dot(i,16+labels[j])<<j;
   factors.push_back(x);
 }
 int g;
 while(cin>>g){
   Vec v{},gap{};
   for(int y=0;y<64;y++){
     int x;cin>>x;assert(cin && x>=0 && x<=2);
     for(int e:labels){
       v[64*e+y]=x==2?0:1-2*x;
       gap[64*e+y]=36;
     }
   }
   int best=10000000,tried=0;
   for(int k=0;k<1024;k++){
     if(any_of(factors.begin(),factors.end(),[k](int x){return (k^x)<k;}))continue;
     Vec z=v;tried++;
     for(int j=0;j<10;j++)if(k>>j&1)
       for(int y=0;y<64;y++)z[64*labels[j]+y]*=-1;
     best=min(best,dual(z,gap,0,best));
   }
   assert(tried==32);
   cout<<g<<" "<<best-320<<endl;
 }
}
