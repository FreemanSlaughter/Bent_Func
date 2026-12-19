#include <array>
#include <algorithm>
#include <vector>
#include <bit>
#include <cstdint>
#include <cassert>
#include <cstdio>
#include <cstdlib>
using namespace std;
constexpr int N=22;
using Row=array<int16_t,N>;
int W[N][N];
int coord[2048];
int perm(int x,int mult,int shift){
 int r=0;for(int k=0;k<11;k++)r|=((x>>k)&1)<<((k*mult+shift)%11);return r;
}
void init(){
 int n=0;
 for(auto &v:coord)v=-1;
 vector<int> reps;
 for(int x=0;x<2048;x++){
  if(__builtin_parity(x)||coord[x]>=0)continue;
  reps.push_back(x);
  for(int s=0;s<11;s++)
    for(int m:{1,3,9,5,4})
      coord[perm(x,m,s)]=n;
  ++n;
 }
 assert(n==N);
 for(int x=0;x<2048;x++)
  if(coord[x]>=0)
   for(int i=0;i<N;i++)W[coord[x]][i]+=1-2*__builtin_parity(x&reps[i]);
 for(int j=0;j<N;j++)printf(" %d",W[j][0]);
 puts("");
}
int main(int argc,char**argv){
 init();
 int cap=argc==2?atoi(argv[1]):64;
 vector<Row>L;
 vector<int>I;
 for(int x=0;x<1<<(N-1);x++){
  Row y{};
  for(int j=0;j<N;j++)
   for(int k=0;k<N;k++)y[k]+=W[j][k]*(j>0&&((x>>(j-1))&1)?-1:1);
  int peak=0;
  for(auto& v:y){v=abs(v);peak=max(peak,int(v));}
  if(peak<=cap){
   L.push_back(y);I.push_back(x);
  }
 }
 fprintf(stderr,"%zu feasible layers\n",L.size());
 int best=10000,a=-1,b=-1;
 unsigned long long cnt=0;
 for(size_t r=0;r<L.size();r++)for(size_t s=0;s<=r;s++){
   int i=0,m=0;
   for(;i<N;i++){
     m=max(m,L[r][i]+L[s][i]);
     if(m>=best)break;
   }
   if(i==N){
     best=m;a=I[r];b=I[s];fprintf(stderr,"%x %x %d\n",a,b,best);
   }
   cnt++;
 }
 printf("cap %d layers %zu pairs %llu minimum %d masks %x %x\n",cap,L.size(),cnt,best,a,b);
 if(cap==64) assert(L.size()==30239 && cnt==457213680 && best==64);
}
