// Weight 576, fixed radical, t = 992 or 1056. Keep assertions enabled.
#define AFF528_LIBRARY
#include "check_aff528.cpp" // Scan, basis, wh, f
#include "model288.hpp"

namespace Fixed576 {
int model;

int q(int x){
 if(model==232)return ((__builtin_popcount(x)+1)/2-1)&1;
 return q288(x);
}
int B(int x){
 if(model==232)return (__builtin_popcount(x)+1)/2%4<2;
 return B288(model,x);
}
int ceiling(int n){return 136*n+63488-112*576-256;}
int residual(int n,int np){
 int p=(n+np-512)/2;
 return ceiling(n)-112*(512+p-n)-80*p;
}
void ten(int np){
 auto d=basis<1024>();
 Scan<16> S;
 Wide T;
 for(int i=0;i<1024;i++){
  int x=d[i],v=q(x)^(np==528);
  S.A[i]=(1-v)*(1-2*B(x));
  S.Y[i]=v*(1-2*B(x));
  T[i]=v;
 }
 wh(T);assert(T[0]==np);
 // L=0 uses the original model. For nonconstant L this is the
 // model after replacing B by B+D', with a possible extra charge.
 int zeroCap=model<=16?(ceiling(np)-80*np-1024)/224:0;
 int extra=model>16?192*((128+model-288)/2):0;
 int affCap=(max(residual(496,np),residual(528,np))-extra)/224;
 int best=INT_MAX,margin=INT_MAX,zero=0,aff=0,trials=0;
 S.run(max(zeroCap,affCap),[&](int h,auto g){
  Wide W;
  int direct=0;
  for(int i=0;i<1024;i++){
   W[i]=g[i]*S.Y[i];
   direct+=g[i]*S.A[i]<0;
  }
  assert(h==direct&&h>=66);
  wh(W);
  if(h<=zeroCap){
   zero++;
   int cost=144*np+224*h;
   for(int a:W){assert(abs(a)%8==4);cost-=4*max(0,abs(a)-16);}
   assert(cost>=80*np+224*h+1024&&cost>ceiling(np));
   best=min(best,cost);
  }
  if(h>affCap)return;
  aff++;
  for(int b=1;b<1024;b++)for(int s:{-1,1}){
   int p=(np+s*T[b])/2;
   int n=512-np+2*p;
   assert(n==496||n==528);
   int price=extra+224*h-residual(n,np);
   if(price>0)continue;
   trials++;
   int delta=64*p;
   for(int i=0;i<1024;i++)delta-=2*max(0,abs(W[i]+s*W[i^b])-32);
   assert(delta>=0);
   assert(price+delta>0);
   margin=min(margin,price+delta);
  }
 });
 cout<<"model "<<model<<", core weight "<<np;
 if(model<=16){
   cout<<", L=0 count "<<zero;
   if(zero)cout<<", least cost "<<best<<" > "<<ceiling(np);
 }
 cout<<", affine count "<<aff<<", hyperplanes "<<trials;
 if(trials)cout<<", least excess "<<margin;
 cout<<endl;
}
}
int main(){
 int p=0;
 for(int i=1;i<64;i++)if(wt(i)==2){
  for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;
  p++;
 }
 assert(p==15);
 for(int id:{1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,232}){
   Fixed576::model=id;
   int t=0,w=0;
   for(int x=0;x<1024;x++)t+=Fixed576::q(x),w+=Fixed576::B(x);
   assert(t==496&&w==(id>99?id:288));
   Fixed576::ten(496);Fixed576::ten(528);
 }
}
