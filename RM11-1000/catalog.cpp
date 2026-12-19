// Input from catalog.py. Enumerate all peak-48 signs in mode 18 with f(0)=0.
#include <iostream>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <bit>
#include <cassert>
using namespace std;

using Mask=array<uint64_t,8>;
using Row=array<int8_t,32>;
int size0[13],size1[29],R[29],I[29],M[13][13],N[29][29],index0[13];

void check(int delta){
 static Mask allowed[13][10][10][10];
 for(auto& a:allowed)for(auto& b:a)for(auto& c:b)for(auto& d:c)d.fill(0);
 Mask all{};
 Row inc[29]{};
 for(int i=0;i<29;i++){
   index0[I[i]]=i;
   for(int j=0;j<29;j++)inc[i][j]=2*N[j][i];
 }
 vector<int> A;
 for(int a=0;a<8192;a++){
   int total=0,c[13]={};
   for(int j=0;j<13;j++){
     int s=(a>>j&1)?-1:1;
     total+=s*size0[j];
     for(int i=0;i<13;i++)c[i]+=s*M[i][j];
   }
   if(total!=1-delta)continue;
   int k=A.size();assert(k<512);A.push_back(a);
   all[k/64]|=1ULL<<(k%64);
   for(int i=0;i<13;i++)for(int u=-9;u<=9;u+=2)for(int v=-9;v<=9;v+=2)for(int w=-9;w<=9;w+=2){
    int d=c[i];
    if(max({abs(delta/2+d+u+v+w),abs(d-u-v+w),abs(d-u+v-w),abs(d+u-v-w)})<=6)
     allowed[i][(u+9)/2][(v+9)/2][(w+9)/2][k/64]|=1ULL<<(k%64);
   }
 }
 cout<<"delta "<<delta<<" first-layer candidates "<<A.size()<<"\n";
 if(A.empty())return;
 int total=73;
 Row values{};values.fill(9);
 int tested=0,solutions[2]={};
 // Gray order updates 29 incidence counts and the signed total together.
 // The omitted t=0 signs have total 73 and cannot contribute.
 for(int t=1;t<(1<<29);t++){
   int j=countr_zero((unsigned)t),b=t^(t>>1),s=(b>>j&1)?-1:1;
   total+=2*s*size1[j];
   for(int i=0;i<32;i++)values[i]+=inc[j][i]*s;
   if(delta==2 ? total!=-1 : abs(total)!=1)continue;
   tested++;
   Mask ok=all;
   for(int i=0;i<13;i++){
     int x=index0[i],y=R[x],z=R[y];
     Mask& m=allowed[i][(values[x]+9)/2][(values[y]+9)/2][(values[z]+9)/2];
     uint64_t live=0;
     for(int k=0;k<8;k++) live|=(ok[k]&=m[k]);
     if(!live)break;
   }
   for(int k=0;k<8;k++)for(auto w=ok[k];w;w&=w-1){
     int a=A[64*k+countr_zero(w)];
     cout<<"sign "<<total+delta<<" masks "<<a<<" "<<b<<"\n";
     solutions[(total+delta+1)/2]++;
   }
 }
 cout<<"tested "<<tested<<" solutions "<<solutions[0]<<" "<<solutions[1]<<"\n";
 assert(solutions[0]==(delta==0?12:0) && solutions[1]==0);
}
int main(){
 for(auto&x:size0)cin>>x;
 for(auto&x:size1)cin>>x;
 for(auto&x:R)cin>>x;
 for(auto&x:I)cin>>x;
 for(auto&row:M)for(auto&x:row)cin>>x;
 for(auto&row:N)for(auto&x:row)cin>>x;
 assert(cin);
 for(int delta:{-2,0,2})check(delta);
}
