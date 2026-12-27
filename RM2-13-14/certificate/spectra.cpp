#ifdef NDEBUG
#error "The certificate requires enabled assertions."
#endif
// Independent, portable verification of the absolute Walsh peaks.
#include <array>
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <cstdint>
using namespace std;
constexpr int N=4096;
int mul(int a,int b){
 int r=0;for(int i=0;i<4;i++)if(b>>i&1)r^=a<<i;
 for(int j=2;j>=0;--j)if((r>>(4+j))&1)r^=19<<j;
 return r;
}
int sq(int a){return mul(a,a);}
int fourth(int a){return sq(sq(a));}
int trace(int a){return a^sq(a)^fourth(a)^sq(fourth(a));}
int herm(int h,int x,int y,int z){
 int v[]={x,y,z};int s=0;
 for(int i=0;i<3;i++){
  s^=trace(mul((h>>(4*i))&15,mul(v[i],fourth(v[(i+1)%3]))));
  int a=(h>>(12+2*i))&3;
  int d=mul((a&1)^((a&2)?7:0),mul(v[i],fourth(v[i])));
  s^=d^sq(d);
 }
 return s;
}
int poly(uint64_t code,int x,int y,int z){
 int v[]={x,y,z};int s=mul(mul(x,y),z);
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){
  int k=i+3*((j-i+2)%3);
  s^=mul((code>>(4*k))&15,mul(sq(v[i]),v[j]));
 }
 return trace(s);
}
using block=array<int16_t,N>;
template<int d> inline void fwht(int16_t *a){
 for(int i=0;i<N;i+=2*d){
  for(int j=i;j<i+d;j++){
   int16_t x=a[j],y=a[j+d];
   a[j]=x+y;a[j+d]=x-y;
  }
 }
 if constexpr(d*2<N)fwht<d*2>(a);
}
int main(int argc,char **argv){
 assert(argc==3);int start=atoi(argv[1]),end=atoi(argv[2]);
 assert(fourth(7)==7);
 alignas(64) block signs[18],base,a;
 for(int j=0;j<18;j++)for(int i=0;i<N;i++)signs[j][i]=1-2*herm(1<<j,i&15,i>>4&15,i>>8);
 uint64_t code,points,stab,orbit,mass,id;
 while(cin>>code>>points>>stab>>orbit>>mass>>id){
   if(id<start||id>end)continue;
   for(int i=0;i<N;i++)base[i]=1-2*poly(code,i&15,i>>4&15,i>>8);
   unsigned char out[1<<18];
   for(int h=0;h<(1<<18);h++){
    if(h){
     auto &delta=signs[__builtin_ctz(h)];
     for(int j=0;j<N;j++)base[j]*=delta[j];
    }
    copy(base.begin(),base.end(),a.begin());fwht<1>(a.data());
    short p=0;
    for(int j=0;j<N;j++)p=max<short>(p,abs(a[j]));
    assert(p%16==0&&p<4096);
    out[h^(h>>1)]=p/16;
   }
   cout.write((char*)out,sizeof(out));cout.flush();
   cerr<<id<<" "<<16*(*max_element(out,out+(1<<18)))<<" "<<clock()/1e6<<endl;
 }
}
