// Enumerate low-weight section extensions as described in j8balanced.md.
#include<bits/stdc++.h>
using namespace std;
using A=array<int,64>;using H=array<int,256>;
int wt(int a){return __builtin_popcount(a);}
int par(int a){return wt(a)&1;}
template<class T> void wh(T& a){
 for(int i=1;i<(int)a.size();i*=2)for(int j=0;j<(int)a.size();j+=2*i)for(int k=j;k<j+i;k++){
  int x=a[k],y=a[k+i];a[k]=x+y;a[k+i]=x-y;
 }
}
A lin[32768]; int ix[15];int rr[1024], L[256];string repr;
void init(){
 int j=0; for(int x=0;x<64;x++)if(wt(x)==2)ix[j++]=x;
 for(int k=0;k<32768;k++)for(int x=0;x<64;x++)lin[k][x]=k?lin[k&(k-1)][x]^( (x&ix[__builtin_ctz(k)])==ix[__builtin_ctz(k)] ):0;
 for(int x=0;x<256;x++)L[x]=wt(x)>>1&1;
}
int ii,relaxed,limit;
void output(int p,const H &P0){
 if(p>limit/4)return;

 H T[3][2];
 for(int j=1;j<4;j++)for(int e=0;e<2;e++){
  auto &a=T[j-1][e];
  for(int x=0;x<256;x++)a[x]=1-2*(P0[x]^rr[x]^rr[x+j*256]^(e&L[x]));
  wh(a);
 }
 for(int k=0;k<4;k++){
  vector<int> v[3];int lo[3]={256,256,256};
  for(int j=0;j<3;j++)for(int u=0;u<256;u++){
   auto &a=T[j][par((j+1)&k)];
   for(int c=0;c<2;c++){
    int w=128-(1-2*c)*a[u]/2;
    if(w>=p && w<=limit-3*p){v[j].push_back(u+256*c);lo[j]=min(lo[j],w);}
   }
  }
  if(p+lo[0]+lo[1]+lo[2]>limit)continue;
  for(int u:v[0])for(int t:v[1])for(int z:v[2]){
   if(!relaxed && ((u^t^z)&255)) continue;
   int sl[3]={u,t,z},w=p;
   for(int j=0;j<3;j++){
    int a=T[j][par((j+1)&k)][sl[j]&255];
    w+=128-(1-2*(sl[j]>>8))*a/2;
   }
   if(w>limit)continue;
   cout<<ii<<" "<<w<<" "<<k<<" "<<sl[0]<<" "<<sl[1]<<" "<<sl[2]<<" ";
   for(int a:P0)cout<<a;
   cout<<"\n";
  }
 }
}
void scan(int r){
 H a;
 for(int j=0;j<4;j++)for(int i=0;i<64;i++)a[i+64*j]=1-2*(rr[i+64*j]^lin[r][i]);
 int mx[4]={};
 for(int j=0;j<4;j++){
  A f;copy(a.begin()+64*j,a.begin()+64*j+64,f.begin());wh(f);
  copy(f.begin(),f.end(),a.begin()+64*j);
  for(auto b:f)mx[j]=max(mx[j],abs(b));
 }
 int goal=256-limit/2;
 if(mx[0]+mx[1]+mx[2]+mx[3]<goal)return;
 for(int i=0;i<64;i++)if(abs(a[i])+mx[1]+mx[2]+mx[3]>=goal)
 for(int j=0;j<64;j++)if(abs(a[i])+abs(a[64+j])+mx[2]+mx[3]>=goal)
 for(int k=0;k<64;k++){
  int addr[4]={i,j,k,i^j^k},score=0;
  for(int z=0;z<4;z++)score+=abs(a[64*z+addr[z]]);
  if(score<goal)continue;
  for(int c=0;c<16;c++){
   int sum=0;
   for(int z=0;z<4;z++)sum+=(1-2*(c>>z&1))*a[64*z+addr[z]];
   if(sum<goal)continue;
   H P;
   for(int t=0;t<256;t++)P[t]=rr[t]^lin[r][t%64]^par(t&addr[t/64])^(c>>(t/64)&1);
   output(128-sum/2,P);
  }
 }
}
int main(){
 init();
 while(cin>>ii>>limit>>relaxed>>repr){
  assert(repr.size()==1024 && limit%4==0);
  for(int i=0;i<1024;i++)rr[i]=repr[i]-48;
  for(int i=0;i<32768;i++)scan(i);
  cout<<"end "<<ii<<"\n";
 }
}
