// Weight 584, fixed radical, t = 992 or 1056. See biased584f.md.
// Compile with g++ -std=c++17 -O3 beside check_aff528.cpp and model292.hpp.
// Keep assertions enabled.
#define AFF528_LIBRARY
#include "check_aff528.cpp" // Scan, basis, wh, f
#include "model292.hpp"

namespace Fixed584 {
const int CORE=292;          // ten-bit weight of J
int W11=2*CORE;              // eleven-bit weight w, changed only by the control
int model;

int q(int x){
 if(model==232)return ((__builtin_popcount(x)+1)/2-1)&1;
 return q292(x);
}
int B(int x){
 if(model==232)return (__builtin_popcount(x)+1)/2%4<2;
 return B292(model,x);
}
// Allowance after 112 per one of J and 256 at the zero of X.
int ceiling(int n){return 136*n+63488-112*W11-256;}
// Nonconstant L: what is left after the inactive ones on L=1 and 80 per active point on L=0.
int residual(int n,int np){
 int p=(n+np-512)/2;
 return ceiling(n)-112*(512+p-n)-80*p;
}
struct Result{int zero=0,best=INT_MAX,minh=INT_MAX,aff=0,trials=0,margin=INT_MAX,survivors=0;};
// np is the weight of the quadratic whose zero level carries the counted ones:
// T itself when L=0, and T+L when L is nonconstant.
Result ten(int np,bool control=false){
 auto d=basis<1024>();
 Scan<16> S;
 Wide T;
 int level=0;
 for(int i=0;i<1024;i++){
  int x=d[i],v=q(x)^(np==528);
  S.A[i]=(1-v)*(1-2*B(x));
  S.Y[i]=v*(1-2*B(x));
  T[i]=v;level+=v;
 }
 assert(level==np);
 wh(T);assert(T[0]==np);
 // Constant zero L: all corrections with 80n+224h+1024 at most the allowance.
 // A control run uses the smallest model at an earlier weight, where the test must not exclude.
 bool core=(model!=232)||control;
 int zeroCap=core?(ceiling(np)-80*np-1024)/224:0;
 if(control)zeroCap=min(zeroCap,70);   // the control only needs the lightest level words
 // Nonconstant L: the model stands for B+D'. For the minimum model D' is nonzero,
 // with at least (128+232-CORE)/2 ones outside B.
 int extra=model==232?192*((128+232-CORE)/2):0;
 int affCap=control?0:(max(residual(496,np),residual(528,np))-extra)/224;
 Result r;
 int limit=max(zeroCap,affCap);
 if(limit<66)return r;       // the level bound leaves nothing to scan
 S.run(limit,[&](int h,auto g){
  Wide W;
  int direct=0;
  for(int i=0;i<1024;i++){
   W[i]=g[i]*S.Y[i];
   direct+=g[i]*S.A[i]<0;
  }
  assert(h==direct&&h>=66&&h%4==2);
  wh(W);
  long long energy=0;
  for(int a:W){assert(abs(a)%8==4);energy+=(long long)a*a;}
  assert(energy==1024LL*np);
  r.minh=min(r.minh,h);
  if(h<=zeroCap){
   r.zero++;
   int cost=144*np+224*h;
   for(int a:W)cost-=4*max(0,abs(a)-16);
   assert(cost>=80*np+224*h+1024);
   if(control){if(cost<=ceiling(np))r.survivors++;}
   else assert(cost>ceiling(np));
   r.best=min(r.best,cost);
  }
  if(h>affCap)return;
  r.aff++;
  for(int b=1;b<1024;b++)for(int s:{-1,1}){
   int p=(np+s*T[b])/2;
   int n=512-np+2*p;
   assert(n==496||n==528);
   int price=extra+224*h-residual(n,np);
   if(price>0)continue;
   r.trials++;
   int delta=64*p;
   for(int i=0;i<1024;i++)delta-=2*max(0,abs(W[i]+s*W[i^b])-32);
   assert(delta>=0);
   assert(price+delta>0);
   r.margin=min(r.margin,price+delta);
  }
 });
 return r;
}
void report(int np,const Result& r){
 cout<<"model "<<model<<", core weight "<<np;
 if(r.minh<INT_MAX)cout<<", least level weight "<<r.minh;
 if(model!=232){
   cout<<", L=0 count "<<r.zero;
   if(r.zero)cout<<", least cost "<<r.best<<" > "<<ceiling(np);
 }
 cout<<", affine count "<<r.aff<<", hyperplanes "<<r.trials;
 if(r.trials)cout<<", least excess "<<r.margin;
 cout<<endl;
}
int run(){
 int p=0;
 for(int i=1;i<64;i++)if(wt(i)==2){
  for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;
  p++;
 }
 assert(p==15);
 // The constants of biased584f.md.
 assert(ceiling(496)==65280&&ceiling(528)==69632);
 assert(residual(496,496)==17408&&residual(496,528)==14336);
 assert(residual(528,496)==22272&&residual(528,528)==19200);
 // The reduction to d=0 and to the minimum model for nonzero D'.
 {
  int Rmax=22272,a=(128+232-CORE)/2;
  assert(a==34);
  assert(192*128+224*20>Rmax);                 // d>0, D'=0
  assert(192*(96+a)+224*20>Rmax);              // d>=96, D' nonzero
  assert(128*40+192*64+96*(66-48)+192*a>Rmax); // d=64, D' nonzero
  int amax=(Rmax-224*66)/192;
  assert(amax==39&&2*amax+CORE-128<260);       // wt(B+D')=2a+CORE-wt D' is below 260, hence 232
  assert(2*amax+CORE-232<192);                 // wt D'=2a+CORE-232 is below 192, hence 128 and a=34
 }
 // Control: at w=464 the minimum model with L=0 is not excluded by this inequality.
 {
  model=232;W11=464;
  Result r=ten(496,true);
  cout<<"control at w=464, minimum model, core weight 496: corrections "<<r.zero
      <<", not excluded "<<r.survivors<<", least cost "<<r.best<<" <= "<<ceiling(496)<<endl;
  assert(r.survivors>0&&r.best<=ceiling(496));
  W11=2*CORE;
 }
 for(int id=1;id<=NCL292+1;id++){
   model=id<=NCL292?id:232;
   int t=0,w=0;
   for(int x=0;x<1024;x++)t+=q(x),w+=B(x);
   assert(t==496&&w==(model==232?232:CORE));
   for(int np:{496,528})report(np,ten(np));
 }
 return 0;
}
}
int main(){return Fixed584::run();}
