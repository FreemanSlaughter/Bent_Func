// Both biased parity weights at w=544. See fixed544.md.
#define AFF528_LIBRARY
#include "check_aff528.cpp"
namespace Case544 {

int model;
#include "model272.hpp"
int q(int x){return model==2?((wt(x)/2)&1):q272(model,x);}
int B(int x){return B272(model,x);}
int Qwt;
int ceiling(int n){return 136*n+63488-112*544-256;}
// Check all hyperplanes L=0 for which a nonzero D' can still fit.
void nine(){
 int high=1<<30,low=high,rows=0,forms=0;
 auto d=basis<512>();Scan<8>S;

 for(int l=1;l<1024;l++){
   auto packed=[&](int start,int b){int f=(l>>start)&((1<<b)-1);return !(f&(f+1));};
   if(model==1 && (!packed(0,6)||wt(l&63)>3||(l&128)||(l&512)))continue;
   if(model==2 && (!packed(0,6)|| ((l&256)&&!(l&64))))continue;
   if(model==3 && (!packed(0,4)||wt(l&15)>2||(l&672)||((l&64)&&!(l&16))))continue;
  for(int e:{0,1})for(int bit:{0,1}){
   int h=l&-l,s=0;
   for(int i=0;i<512;i++){
    int x=d[i]%h+2*(d[i]-d[i]%h);x|=h*(__builtin_parity(l&x)^e);
    int active=q(x)^bit;s+=active;
    S.A[i]=(1-active)*(1-2*B(x));S.Y[i]=active*(1-2*B(x));
   }
   if(s!=256&&s!=272)continue;
   rows++;
   int room=(s==256?26752:23680)-8448;
   int cap=(room-20*224)/224;
   S.run(cap,[&](int k,auto g){
    forms++;for(int i=0;i<512;i++)g[i]*=S.Y[i];
    wh(g);
    int extra=64*s;
    for(int a:g)extra-=8*max(0,abs(a)-16);
    assert(extra>=0);
    int nz=extra+224*(k+20)+192*max(0,64-k);
    int z=extra+224*max(66,k+20);

    assert(min(nz,z)>room);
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
  int x=d[i],v=q(x)^(nprime!=Qwt);
  S.A[i]=(1-v)*(1-2*B(x));S.Y[i]=v*(1-2*B(x));active[i]=v;
 }
 Wide T=active;wh(T);assert(T[0]==nprime);
 int limit=(ceiling(nprime)-80*nprime-1024)/224;
 int affine=nprime==496?119:105, best=INT_MAX, naff=0;
 int first=1024,cnt=0,trials=0,late=0,fail=0;
 S.run(limit,[&](int h,auto g){
  first=min(first,h);cnt++;
  Wide W,r;
  for(int i=0;i<1024;i++)r[i]=g[i]*(S.A[i]+S.Y[i]), W[i]=g[i]*S.Y[i];
  wh(W);
  int cost0=144*nprime+224*h;
  for(int a:W){assert(abs(a)%8==4);cost0-=4*max(0,abs(a)-16);}
  assert(cost0>ceiling(nprime));
  best=min(best,cost0);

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
 assert(fail==0);
 cout<<"T+L weight "<<nprime<<" cap "<<limit<<" min "<<first<<" corrections "<<cnt
     <<" best "<<best<<" ceiling "<<ceiling(nprime)<<endl<<"Affine difference, cap "<<affine<<" corrections "<<naff<<" hyperplanes "<<trials<<" odd tests "<<late<<" unresolved "<<fail<<endl;

}
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}

 for(Case544::model=1;Case544::model<=3;Case544::model++){
   int t=0,w=0;
   for(int x=0;x<1024;x++)t+=Case544::q(x),w+=Case544::B(x);
   cout<<"Class "<<Case544::model<<" weight "<<w<<" active "<<t<<endl;
   assert((t==496||t==528)&&w==272);
   Case544::Qwt=t;
   Case544::nine();Case544::ten(496);Case544::ten(528);
 }
}
