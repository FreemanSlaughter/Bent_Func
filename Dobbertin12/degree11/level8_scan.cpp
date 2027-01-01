#include <bits/stdc++.h>
using namespace std;
int dot(int a,int b){return __builtin_parity(a&b);}
int Q(int x){return __builtin_parity(x&(x>>1)&85);}
int C(int x){return __builtin_popcount(x&(x>>1)&85)>>1&1;}
void fwt(int* a,int n){
 for(int k=1;k<n;k*=2)for(int i=0;i<n;i+=2*k)for(int j=i;j<i+k;j++){
  int t=a[j];a[j]+=a[j+k];a[j+k]=t-a[j+k];
 }
}
int V[256],P[16],s[64][16];
vector<int> vals[2];
int cap,corr;
int count0;
void scan(int t){
 vals[t].clear();
 int bound=128+(t?-8:8)-2*cap;
 int F[16][16];
 for(int h=0;h<64;h+=2){
  for(int y=0;y<16;y++){
   for(int x=0;x<16;x++){
    int i=16*y+x;F[y][x]=Q(i)==t?s[h][x]*(1-2*V[i]):0;
   }
   fwt(F[y],16);
  }
  int a[16],z[16],r[16];
  for(int u=0;u<65536;u++){
   a[0]=0;for(int i=1;i<16;i++)a[i]=a[i&(i-1)]^((u>>(4*__builtin_ctz(i)))&15);
   for(int b=0;b<16;b++){
    int sum=0;
    for(int i=0;i<16;i++){z[i]=F[i][a[i]^b];sum+=abs(z[i]);}
    if(sum<bound)continue;
    count0++;
    for(int k=0;k<64;k++){
     for(int i=0;i<16;i++)r[i]=z[i]*s[k][i];
     fwt(r,16);
     int l=0;for(int i:r)l=max(l,abs(i));
     if(l>=bound)vals[t].push_back(h|(k<<6)|(u<<12));
    }
   }
  }
 }
 sort(vals[t].begin(),vals[t].end());
 vals[t].erase(unique(vals[t].begin(),vals[t].end()),vals[t].end());
}
int main(int argc,char**argv){
 for(int i=0;i<16;i++){
  int k=0;
  for(int m=1;m<16;m++)if(__builtin_popcount(m)==2){P[i]|=((i&m)==m)<<k;k++;}
  for(int a=0;a<64;a++)s[a][i]=1-2*dot(P[i],a);
 }
 int j=0,h,e,n;while(cin>>h>>e>>n){
  j++;
  for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  cap=atoi(argv[1])/2-h;
  for(int t=0;t<2;t++){
   count0=0;scan(t);
   cout<<j<<" level "<<t<<" cap "<<cap<<" viable "<<count0<<" polars "<<vals[t].size()<<endl;
   ofstream f("set"+to_string(j)+to_string(t));for(int i:vals[t])f<<i<<' ';
  }
 }
 return 0;
}
