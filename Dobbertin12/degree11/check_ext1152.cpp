#include <algorithm>
#include <iostream>
#include <cassert>
#include <cstdint>
using namespace std;
using U=uint32_t;
int wt(U x){return __builtin_popcount(x);}
int main(){
 U x[6]={},p[1024]={},a[64]={};
 x[5]=~U(0);
 for(int i=0;i<5;i++)for(int j=0;j<32;j++)if(j>>i&1)x[i]|=U(1)<<j;
 for(int i=0;i<6;i++)for(int j=0;j<(1<<i);j++)a[j+(1<<i)]=a[j]^x[i];
 int b=1;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
    U h=x[i]&x[j];
    for(int k=0;k<b;k++)p[b+k]=p[k]^h;
    b*=2;
 }
 U t[2];
 t[0]=(x[0]&x[1])^x[0]^x[1]^(x[2]&x[3]);
 t[1]=t[0]^x[4];
 int best=999;
 for(int pp=1;pp<1024;pp++)for(int k=1;k<32;k++)for(int l=0;l<32;l++){
    int loss=0;
    for(int i=0;i<2;i++){
       int low=999;
       for(U w:a){
          U m=p[pp]^w;
          int cost=7*wt(m&~t[i]);
          for(int c=0;c<2;c++)for(int d=0;d<2;d++){
             U K=a[k+c*32], L=a[l+d*32];
             low=min(low,cost+6*wt(((m^K)|((i?m:0)^L))&t[i]));
          }
       }
       loss+=low;
    }
    best=min(best,loss);
 }
 assert(best==76);
 cout<<"Nonconstant exterior slope, minimum F charge /28: "<<best<<endl;
}
