// Classify point sets of sizes 12, 14, 16 by their affine dependences.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
using namespace std;
int parity(int i){return __builtin_parity(i);}

template<int n> void classify(long long expected, int reps){
 constexpr int d=n-11, lim=1<<d;
 using Basis=array<int,d>;
 using Columns=array<int,n>;
 Columns a{},pts{};
 for(int i=0;i<d;i++)a[i]=1<<i;
 int m=0;
 for(int i=0;i<lim;i++)if(parity(i))pts.at(m++)=i;
 set<Columns> seen;
 long long count=0,survive=0,keep=0;
 auto gen=[&](auto&& self,int j,int k)->void{
  if(j<n){
   for(int i=k;i<m;i++){a[j]=pts[i];self(self,j+1,i);}return;
  }
  count++;
  Basis rows{};
  for(int h=0;h<n;h++)
   for(int t=a[h];t;t&=t-1)rows[__builtin_ctz(t)]|=1<<h;
  int sum=0;
  for(int r:rows){if(parity(r))return;sum^=r;}
  assert(sum==(1<<n)-1);
  int ker[lim]={};
  for(int i=1;i<lim-1;i++){
   int x=ker[i]=ker[i&(i-1)]^rows[__builtin_ctz(i)];
   if(__builtin_popcount(x)<4)return;
   int flag=0;for(int r:rows)flag|=parity(r&x);
   if(!flag)return;
  }
  survive++;
  Columns b=a;
  sort(b.begin(),b.end());
  if(seen.count(b))return;
  keep++;
  Basis deps{};
  // Replace the distinguished basis by every ordered column basis.
  auto build=[&](auto&& fn,int p,unsigned mask)->void{
   if(p<d){
    for(int i=0;i<n;i++){
     if(i && b[i]==b[i-1])continue;
     if((mask>>b[i])&1)continue;
     deps[p]=b[i];
     unsigned z=mask;
     for(unsigned x=mask;x;x&=x-1)z|=1u<<(__builtin_ctz(x)^b[i]);
     fn(fn,p+1,z);
    }
    return;
   }
   int im[lim]={},pre[lim]={};
   for(int i=0;i<lim;i++){
    if(i)im[i]=im[i&(i-1)]^deps[__builtin_ctz(i)];
    pre[im[i]]=i;
   }
   Columns c{};
   for(int i=0;i<n;i++)c[i]=pre[b[i]];
   sort(c.begin(),c.end());
   seen.insert(c);
  };
  build(build,0,1u);
  cout<<n;
  for(int r:rows)cout<<" "<<r;
  cout<<endl;
 };
 gen(gen,d,0);
 cerr<<n<<" : "<<count<<" multisets, "<<survive<<" valid, "<<keep<<" representatives"<<endl;
 assert(count==expected && keep==reps && seen.size()==survive);
}
int main(){
 classify<12>(1,1);
 classify<14>(364,3);
 classify<16>(7726160,43);
}
