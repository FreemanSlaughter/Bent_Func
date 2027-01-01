// Sparse parity reconstruction in paired coordinates.
#include <bits/stdc++.h>
using namespace std;
using Mask=unsigned __int128;
using Word=array<unsigned char,1024>;
int wt(int x){return __builtin_popcount(x);}
int low(int a){return a&-a;}
Word sgn,quart;
template<int k> void transform(Word &x){
 if constexpr(k<1024){
  for(int i=0;i<1024;i+=2*k)for(int j=i;j<i+k;j++)x[j+k]-=x[j];
  transform<2*k>(x);
 }
}
struct Solver{
 vector<int> mon,eq;
 Mask inv[256];
 void init(int d){
  for(int a=0;a<1024;a++){
   if(wt(a)==d)mon.push_back(a);
   if(wt(a)==4+d)eq.push_back(a);
  }
  Mask cols[120]={};
  assert(mon.size()<=120);
  // Gaussian elimination of one equation per output monomial.
  for(Mask &z:inv)z=0;
  int r=0;
  for(int j=0;j<(int)eq.size();j++){
   int b=eq[j];Mask x=0;
   for(int i=0;i<(int)mon.size();i++){
    int a=mon[i];
    if((a&b)==a&&quart[a^b])x|=Mask(1)<<i;
   }
   inv[j]=x;
   while(x){
    int p=__builtin_ctzll((uint64_t)x?(uint64_t)x:(uint64_t)(x>>64))+((uint64_t)x?0:64);
    if(!cols[p]){cols[p]=x;r++;break;}
    x^=cols[p];
   }
  }
  assert(r==(int)mon.size());
 }
 bool solve(const Word &rhs,Word &correction){
  Mask piv[120]={};int vals[120]={};
  for(int j=0;j<(int)eq.size();j++){
   Mask x=inv[j];int v=(rhs[eq[j]]>>3)&1;
   while(x){
    int p=__builtin_ctzll((uint64_t)x?(uint64_t)x:(uint64_t)(x>>64))+((uint64_t)x?0:64);
    if(!piv[p]){piv[p]=x;vals[p]=v;break;}
    x^=piv[p];v^=vals[p];
   }
   if(!x&&v)return false;
  }
  Mask result=0;
  for(int i=int(mon.size())-1;i>=0;i--){
   Mask b=result&piv[i];
   int u=vals[i]^__builtin_parityll((uint64_t)b^(uint64_t)(b>>64));
   result|=Mask(u)<<i;
   correction[mon[i]]=u;
  }
  return true;
 }
}solver[4];
long long countall,reached[5];
map<pair<int,int>,long long> stats;
void test(const vector<int>&points){
 ++countall;
 int n=points.size(),r[10]={};
 for(int i=0;i<n;i++)for(int j=0;j<10;j++)r[j]|=(points[i]>>j&1)<<i;
 for(int i=0;i<10;i+=2){
  int j=i+1;while(j<10&&!__builtin_parity(r[i]&r[j]))j++;
  assert(j<10);swap(r[j],r[i+1]);
  for(j=i+2;j<10;j++){
   int u=__builtin_parity(r[i]&r[j]),v=__builtin_parity(r[i+1]&r[j]);
   if(u)r[j]^=r[i+1];if(v)r[j]^=r[i];
  }
 }
 Word E{},D=quart;
 for(int i=0;i<n;i++){
  int p=0;for(int j=0;j<10;j++)p|=((r[j]>>i)&1)<<j;
  assert(!E[p]);E[p]=1;
 }
 for(int d=3;d>=0;d--){
  Word a;
  for(int i=0;i<1024;i++)a[i]=sgn[i]*(1-4*D[i])+8*E[i];
  transform<1>(a);
  for(int i=0;i<1024;i++)if(wt(i)>=5){
   assert(!(a[i]&7));
   if(wt(i)>=5+d)assert(!(a[i]&15));
  }
  if(!d)break;
  Word b{};
  if(!solver[d].solve(a,b))return;
  transform<1>(b);
  for(int i=0;i<1024;i++)D[i]^=b[i]&1;
  reached[d]++;
 }
 int f[1024],w=0;
 for(int i=0;i<1024;i++)w+=D[i],f[i]=1-2*D[i];
 for(int k=1;k<1024;k*=2)for(int i=0;i<1024;i++)if(!(i&k)){
  int a=f[i],b=f[i^k];f[i]=a+b;f[i^k]=a-b;
 }
 int l=0;
 for(int a:f)l+=abs(a);
 stats[{min(w,1024-w),l}]++;
}
int main(int argc,char**argv){
 for(int i=0;i<1024;i++){
  int p=wt(i&(i>>1)&341);
  sgn[i]=1-2*(p&1);quart[i]=p>>1&1;
 }
 for(int d=1;d<=3;d++)solver[d].init(d);
 assert(argc==2);int n=atoi(argv[1]),x;assert(n==12||n==14||n==16||n==18);
 while(cin>>x){
  vector<int> pts={0};for(int i=0;i<10;i++)pts.push_back(1<<i);
  pts.push_back(x>>1);
  for(int i=12;i<n;i++){if(!(cin>>x))abort();pts.push_back(x>>1);}
  test(pts);
 }
 assert(countall==(n==12?1:n==14?3:n==16?44:7111));
 if(n==12)assert(stats.size()==1 && stats.begin()->first.first==232);
 if(n==14||n==18)assert(stats.empty());
 if(n==16)assert(stats.size()==2 && stats.begin()->first.first==288 && stats.rbegin()->first.first==348);
 cout<<"Tested "<<countall<<" through "<<reached[3]<<" "<<reached[2]<<" "<<reached[1]<<endl;
 for(auto [x,n]:stats)cout<<x.first<<" "<<x.second<<" "<<n<<endl;
}
