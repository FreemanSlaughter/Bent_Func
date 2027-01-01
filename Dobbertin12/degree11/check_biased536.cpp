// Both biased parity weights at w=536. See biased536.md.
#define AFF528_LIBRARY
#include "check_aff528.cpp"
namespace Case536 {
int m(int x){return (wt(x&15)+1)/2+(wt((x>>4)&15)+1)/2+(wt(x>>8)+1)/2-2;}
int q(int x){return (m(x)+4)%2;}
int B(int x){return (m(x)+5)%4<2;}
int ceiling(int n){return 136*n+63488-112*536-256;}
// Check all hyperplanes L=0 for which a nonzero D' can still fit.
void nine(){
 int high=1<<30,low=high,rows=0,forms=0;
 auto d=basis<512>();Scan<8>S;
 for(int a=0;a<=2;a++)for(int b=0;b<=a;b++)for(int c=0;c<=1;c++){
  int l=(1<<a)-1+16*((1<<b)-1)+256*c;
  if(!l)continue;
  for(int e:{0,1})for(int bit:{0,1}){
   int h=l&-l,s=0;
   for(int i=0;i<512;i++){
    int x=d[i]%h+2*(d[i]-d[i]%h);x|=h*(__builtin_parity(l&x)^e);
    int active=q(x)^bit;s+=active;
    S.A[i]=(1-active)*(1-2*B(x));S.Y[i]=active*(1-2*B(x));
   }
   if(s!=256&&s!=272)continue;
   rows++;
   int room=(s==256?27648:24576)-8832;
   int cap=(room-20*224)/224;
   S.run(cap,[&](int k,auto g){
    forms++;for(int i=0;i<512;i++)g[i]*=S.Y[i];
    wh(g);
    int extra=64*s;
    for(int a:g)extra-=8*max(0,abs(a)-16);
    assert(extra>=0);
    int nz=extra+224*(k+20)+192*max(0,64-k);
    int z=extra+224*max(66,k+20);
    assert(nz>room&&z>room);
    int& best=s==256?high:low;
    best=min(best,min(nz,z)-room);
   });
  }
 }
 cout<<"Nine-bit restrictions "<<rows<<" quadratic corrections "<<forms
     <<" margins for 256,272 "<<high<<" "<<low<<endl;
}
void ten(int nprime){
 auto d=basis<1024>();Scan<16>S;
 Wide active;
 for(int i=0;i<1024;i++){
  int x=d[i],v=q(x)^(nprime==496);
  S.A[i]=(1-v)*(1-2*B(x));S.Y[i]=v*(1-2*B(x));active[i]=v;
 }
 Wide T=active;wh(T);assert(T[0]==nprime);
 int limit=(ceiling(nprime)-80*nprime-1024)/224;
 int affine=nprime==496?123:109, best=INT_MAX, naff=0;
 int first=1024,cnt=0,trials=0,late=0,fail=0;
 S.run(limit,[&](int h,auto g){
  first=min(first,h);cnt++;
  Wide W,r;
  for(int i=0;i<1024;i++)r[i]=g[i]*(S.A[i]+S.Y[i]), W[i]=g[i]*S.Y[i];
  wh(W);
  int cost0=144*nprime+224*h;
  for(int a:W){assert(abs(a)%8==4);cost0-=4*max(0,abs(a)-16);}
  best=min(best,cost0);
  assert(cost0>ceiling(nprime));
  if(h>affine)return;
  naff++;
  for(int b=1;b<1024;b++)for(int m=0;m<2;m++){
   int p=(nprime+(m?-T[b]:T[b]))/2;
   int n=512-nprime+2*p;
   assert(n==496||n==528);
   int base=112*(512+p-n)+224*h;
   if(base+80*p>ceiling(n))continue;
   trials++;
   int cost=base+144*p;
   for(int i=0;i<1024;i++)cost-=2*max(0,abs(W[i]+(m?-W[i^b]:W[i^b]))-32);
   if(cost>ceiling(n))continue;
   late++;Wide L;
   for(int i=0;i<1024;i++)L[i]=m^__builtin_parity(i&b);
   if(!odd(L,active,r,ceiling(n)-cost))fail++;
  }
 });
 cout<<"T+L weight "<<nprime<<" cap "<<limit<<" min "<<first<<" corrections "<<cnt
     <<" best "<<best<<" ceiling "<<ceiling(nprime)<<endl<<"Affine difference, cap "<<affine<<" corrections "<<naff<<" hyperplanes "<<trials<<" odd tests "<<late<<" unresolved "<<fail<<endl;
 assert(!fail);
}
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 int t=0,w=0;
 for(int x=0;x<1024;x++)t+=Case536::q(x),w+=Case536::B(x);
 assert(t==528&&w==268);
 Case536::nine();Case536::ten(496);Case536::ten(528);
}
