#ifdef NDEBUG
#error "The certificate requires enabled assertions."
#endif
// Verify the two claimed bounds using absolute Walsh peaks stored in profiles.bin.
// All field arithmetic here is in the basis 1,a,a^2,a^3 with a^4=a+1.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr int N=4096, R=1<<18;
using Vec=array<int,3>;
int P[16][16],Q[16],T[16],B[N];
Vec vec(int i){return {i&15,i>>4&15,i>>8};}
int dot(Vec x, Vec y){return P[x[0]][y[0]]^P[x[1]][y[1]]^P[x[2]][y[2]];}
int normtrace(int a){assert(Q[a]==a);return a^P[a][a];}
int H(int h,Vec v){
 int r=0;
 for(int i=0;i<3;i++){
  int c=(h>>(12+2*i))&3, d=(c&1)^((c&2)?7:0);
  r^=normtrace(P[d][P[v[i]][Q[v[i]]]]);
  r^=T[P[(h>>(4*i))&15][P[v[i]][Q[v[(i+1)%3]]]]];
 }
 return r;
}
vector<array<int,4>> directions;
void prepare(){
 for(int i=0;i<16;i++)for(int j=0;j<16;j++){
   int a=i,b=j,s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&16)a^=19;}
   P[i][j]=s;
 }
 for(int i=0;i<16;i++){
   Q[i]=P[P[i][i]][P[i][i]];
   int t=i^Q[i];T[i]=normtrace(t);
 }
 for(int x=0;x<N;x++)for(int k=0;k<18;k++)B[x]|=H(1<<k,vec(x))<<k;
 bool seen[R]={};
 for(int i=1;i<N;i++){
   Vec v=vec(i);int j=0;while(!v[j])j++;
   if(v[j]!=1)continue;
   array<int,4> L{};
   for(int a=1;a<=3;a++){
     int c=(a&1)^((a&2)?7:0);
     for(int k=0;k<3;k++){
       int u=P[c][v[k]],d=P[u][Q[v[k]]];
       int r=(d==0?0:d==1?1:d==7?2:3);
       L[a]|=(r<<(12+2*k))|(P[u][Q[v[(k+1)%3]]]<<(4*k));
     }
     assert(!seen[L[a]]&&L[a]);seen[L[a]]=true;
     // Check directly, without relying on the expansion used above.
     for(int x=0;x<N;x++){
       int y=dot(v,vec(x));
       assert(__builtin_parity(B[x]&L[a])==normtrace(P[c][P[y][Q[y]]]));
     }
   }
   assert((L[1]^L[2])==L[3]);
   directions.push_back(L);
 }
 assert(directions.size()==273);
}
int F[N],A[4][N];
void polynomial(uint64_t code){
 for(int x=0;x<N;x++){
   auto v=vec(x);
   int s=P[v[0]][P[v[1]][v[2]]];
   for(int j=0;j<9;j++){
     int a=v[j%3],b=v[(j+1+j/3)%3];
     s^=P[(code>>(4*j))&15][P[P[a][a]][b]];
   }
   F[x]=T[s];
 }
}
void walsh(int *a,int h){
 for(int i=0;i<N;i++)a[i]=(F[i]^__builtin_parity(B[i]&h))?-1:1;
 for(int k=1;k<N;k*=2)for(int j=0;j<N;j+=k*2)for(int i=j;i<j+k;i++){
   int u=a[i],v=a[i+k];a[i]=u+v;a[i+k]=u-v;
 }
 for(int i=0;i<N;i++)a[i]=abs(a[i]);
}
int main(){
 prepare();
 ifstream prof("profiles.bin",ios::binary);
 unsigned char w[R];int count=0,pairmax=0,relaxed=0,checked=0,exact=0;
 uint64_t code,points,stab,size,mass,id;
 while(cin>>code>>points>>stab>>size>>mass>>id){
  ++count;
  assert(id==count);
  if (!prof.read((char*)w,R)) { cerr << "Missing or truncated profiles.bin\n"; return 1; }
  polynomial(code);
  for(int i=0;i<R;i++){
   // Any quartet may be translated to put its largest peak first.
   int p=16*w[i]; if(p*4<1408)continue;
   for(auto L:directions){
    int m[]={p,16*w[i^L[1]],16*w[i^L[2]],16*w[i^L[3]]};
    for(int j=1;j<4;j++)pairmax=max(pairmax,p+m[j]);
    int s=p+m[1]+m[2]+m[3];relaxed=max(relaxed,s);
    if(s<1408)continue;
    bool skip=false;
    for(int j=1;j<4;j++)if(m[j]>p||(m[j]==p&&(i^L[j])<i))skip=true;
    if(skip)continue;
    checked++;
    vector<int> cand[4];
    for(int j=0;j<4;j++){
      walsh(A[j],i^L[j]);
      assert(m[j]==*max_element(A[j],A[j]+N));
      for(int x=0;x<N;x++)if(A[j][x]+s-m[j]>=1408)cand[j].push_back(x);
    }
    for(int a:cand[0])for(int b:cand[1])for(int c:cand[2]){
      int sum=A[0][a]+A[1][b]+A[2][c]+A[3][a^b^c];
      exact=max(exact,sum);
    }
   }
  }
 }
 assert(count==122 && prof.peek()==EOF);
 cout<<"classes "<<count<<", lines "<<directions.size()<<", quartets checked "<<checked<<"\n"
     <<"13 variables, peak "<<pairmax<<", distance "<<(8192-pairmax)/2<<"\n"
     <<"14 variables, relaxed peak "<<relaxed<<", compatible peak "<<exact<<", distance "<<(16384-exact)/2<<"\n";
 assert(pairmax==800 && relaxed==1536 && exact==1408 && checked==2273);
}
