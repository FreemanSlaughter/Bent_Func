// Fixed radical, t = 992 or 1056: tests that are uniform in the weight w.
// For every classified ten-bit coset B0+RM(2,10) this runs the L=0 test and the
// nonconstant-L test of biased584f.md with the allowances at w=584, and prints the
// margins. A positive margin excludes the coset at every w>=584, see fixedrad_uniform.md.
// Compile with g++ -std=c++17 -O3 beside check_aff528.cpp and the model headers.
// With -DWITH296 the classes of weight 296 in model296.hpp are included,
// with -DWITH300 also those of weight 300 in model300.hpp,
// and with -DWITH304 also those of weight 304 in model304.hpp.
// The last function checks the arithmetic of the transform bound in fixedrad_uniform.md.
// With the argument "summary" the two lines for each coset are not printed.
// Keep assertions enabled.
#define AFF528_LIBRARY
#include "check_aff528.cpp" // Scan, basis, wh, f, and the model of weight 264 as ::q, ::B
#include "model272.hpp"
#include "model276.hpp"
#include "model280.hpp"
#include "model284.hpp"
#include "model288.hpp"
#include "model292.hpp"
#ifdef WITH304
#define WITH300
#include "model304.hpp"
#endif
#ifdef WITH300
#define WITH296
#include "model300.hpp"
#endif
#ifdef WITH296
#include "model296.hpp"
#endif

namespace Cosets {
struct Model{int weight,id;};
Model M;
int pc(int x){return __builtin_popcount(x);}
int m260(int x){return (pc(x&63)+1)/2+int(bool(x&192))+int(bool(x&768))-2;}
int m268(int x){return (pc(x&15)+1)/2+(pc((x>>4)&15)+1)/2+(pc(x>>8)+1)/2-2;}
// The quadratic of the model. Its weight is 496 or 528.
int q(int x){
 switch(M.weight){
  case 232:return ((pc(x)+1)/2-1)&1;
  case 260:return (m260(x)+4)%2;
  case 264:return ::q(x);
  case 268:return (m268(x)+4)%2;
  case 272:return q272(M.id,x);
  case 276:return q276(M.id,x);
  case 280:return q280(x);
  case 284:return q284(x);
  case 288:return q288(x);
  case 292:return q292(x);
#ifdef WITH296
  case 296:return q296(x);
#endif
#ifdef WITH300
  case 300:return q300(x);
#endif
#ifdef WITH304
  case 304:return q304(x);
#endif
 }
 abort();
}
int B(int x){
 switch(M.weight){
  case 232:return (pc(x)+1)/2%4<2;
  case 260:return (m260(x)+5)%4<2;
  case 264:return ::B(x);
  case 268:return (m268(x)+5)%4<2;
  case 272:return B272(M.id,x);
  case 276:return B276(M.id,x);
  case 280:return B280(M.id,x);
  case 284:return B284(M.id,x);
  case 288:return B288(M.id,x);
  case 292:return B292(M.id,x);
#ifdef WITH296
  case 296:return B296(M.id,x);
#endif
#ifdef WITH300
  case 300:return B300(M.id,x);
#endif
#ifdef WITH304
  case 304:return B304(M.id,x);
#endif
 }
 abort();
}
// Allowances at w=584, the least open weight. They decrease by 112 per unit of w.
const int W0=584;
int ceiling(int n){return 136*n+63488-112*W0-256;}
int residual(int n,int np){
 int p=(n+np-512)/2;
 return ceiling(n)-112*(512+p-n)-80*p;
}
// The model has degree four, and its fourth part is the divided square of the polar of q.
void family(){
 static int a[1024],c[1024],tb[1024],tq[1024];
 int wB=0,wq=0;
 for(int x=0;x<1024;x++){a[x]=tb[x]=B(x);c[x]=tq[x]=q(x);wB+=a[x];wq+=c[x];}
 assert(wB==M.weight&&(wq==496||wq==528));
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(i&p){a[i]^=a[i^p];c[i]^=c[i^p];}
 for(int i=0;i<1024;i++){
  if(pc(i)>2)assert(!c[i]);
  if(pc(i)>4)assert(!a[i]);
  if(pc(i)==4){
   int b[4],k=0;
   for(int j=0;j<10;j++)if(i>>j&1)b[k++]=1<<j;
   int pf=(c[b[0]|b[1]]&c[b[2]|b[3]])^(c[b[0]|b[2]]&c[b[1]|b[3]])^(c[b[0]|b[3]]&c[b[1]|b[2]]);
   assert(a[i]==pf);
  }
 }
 // Translation: B(x+u)+B(x)+q(x)Q(u,x) is quadratic or lower for every u,
 // where Q is the polar of q. So the translates of the coset are the cosets B+q*linear.
 for(int u=1;u<1024;u++){
  static int t[1024];
  for(int x=0;x<1024;x++)t[x]=tb[x^u]^tb[x]^(tq[x]&(tq[x^u]^tq[x]^tq[u]^tq[0]));
  for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(i&p)t[i]^=t[i^p];
  for(int i=0;i<1024;i++)if(pc(i)>2)assert(!t[i]);
 }
 // The polar is nonsingular.
 int row[10]={};
 for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(i!=j&&c[(1<<i)|(1<<j)])row[i]|=1<<j;
 int rank=0;
 for(int bit=0;bit<10;bit++){
  int k=rank;while(k<10&&!(row[k]>>bit&1))k++;
  if(k==10)continue;
  swap(row[k],row[rank]);
  for(int j=0;j<10;j++)if(j!=rank&&(row[j]>>bit&1))row[j]^=row[rank];
  rank++;
 }
 assert(rank==10);
}
struct Result{
 int zero=0,minh=INT_MAX,zeroMargin=INT_MAX;   // L=0
 int light=0;                                  // corrections with h=66
 int lightTotal=INT_MAX;                       // least wt(B+V+T*lambda) over those, lambda affine
 int witness=0;                                // those with an explicit word of weight 232 in the coset
 int aff=0,trials=0,affMargin=INT_MAX;         // nonconstant L, D'=0
};
// np is the weight of the quadratic whose zero level carries the counted ones.
Result ten(int np){
 auto d=basis<1024>();
 Scan<16> S;
 Wide T;
 int wq=0;
 for(int x=0;x<1024;x++)wq+=q(x);
 for(int i=0;i<1024;i++){
  int x=d[i],v=q(x)^(wq!=np);
  S.A[i]=(1-v)*(1-2*B(x));
  S.Y[i]=v*(1-2*B(x));
  T[i]=v;
 }
 const Wide T0=T;      // indicator of T=1 in index order
 wh(T);assert(T[0]==np);
 int zeroCap=(ceiling(np)-80*np-1024)/224;
 int affCap=max(residual(496,np),residual(528,np))/224;
 assert(zeroCap==(np==496?109:117)&&affCap==(np==496?99:85)&&affCap<=zeroCap);
 Result r;
 S.run(zeroCap,[&](int h,auto g){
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
  r.zero++;
  if(h==66){
   // The word B+V+T*lambda has h ones on T=0 and (np-|W(lambda)|)/2 or more on T=1.
   int top=0,arg=0;
   for(int i=0;i<1024;i++)if(abs(W[i])>top){top=abs(W[i]);arg=i;}
   r.light++;
   r.lightTotal=min(r.lightTotal,h+(np-top)/2);
   // Explicit check. The word f=B+V+T*(lambda+eps) at the largest transform value has
   // weight h+(np-top)/2, and some translate of f differs from B by a quadratic or lower word.
   static int f[1024],t[1024];
   int eps=W[arg]<0,wf=0;
   for(int i=0;i<1024;i++){
    assert(d[i^arg]==(d[i]^d[arg]));             // the index map is linear
    int x=d[i];
    f[x]=B(x)^(g[i]<0)^(T0[i]&(__builtin_parity(i&arg)^eps));
    wf+=f[x];
   }
   assert(wf==h+(np-top)/2);
   bool found=false;
   for(int u=0;u<1024&&!found;u++){
    for(int x=0;x<1024;x++)t[x]=f[x^u]^B(x);
    for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(i&p)t[i]^=t[i^p];
    found=true;
    for(int i=0;i<1024;i++)if(pc(i)>2&&t[i]){found=false;break;}
   }
   r.witness+=found;
  }
  int cost=144*np+224*h;
  for(int a:W)cost-=4*max(0,abs(a)-16);
  assert(cost>=80*np+224*h+1024);
  r.zeroMargin=min(r.zeroMargin,cost-ceiling(np));
  if(h>affCap)return;
  r.aff++;
  for(int b=1;b<1024;b++)for(int s:{-1,1}){
   int p=(np+s*T[b])/2;
   int n=512-np+2*p;
   assert(n==496||n==528);
   int price=224*h-residual(n,np);
   if(price>0)continue;
   r.trials++;
   int delta=64*p;
   for(int i=0;i<1024;i++)delta-=2*max(0,abs(W[i]+s*W[i^b])-32);
   assert(delta>=0);
   r.affMargin=min(r.affMargin,price+delta);
  }
 });
 return r;
}
// Least multiple of four beta>=292 at which a margin m, taken at 292, becomes positive.
int threshold(int m){
 if(m==INT_MAX||m>0)return 292;
 int steps=(-m)/896+1;          // 224 per unit of beta, 896 per step of four
 return 292+4*steps;
}
int worst=292;
vector<string> late;
int cost232=0,aff232=0;   // the minimum coset, quadratic of weight 496
vector<string> minimal;   // classes found to lie in the minimum coset
bool quiet=false;         // with the argument "summary" only the table by weight is printed
// One row of the table in fixedrad_uniform.md: the classes of one weight,
// with those in the minimum coset kept apart.
struct Row{
 int weight;bool minimum;
 int classes=0,h528=INT_MAX,h496=INT_MAX,zero=INT_MAX,affClasses=0,aff=INT_MAX,need=0;
};
vector<Row> table;
void run(int weight,int id){
 M={weight,id};
 family();
 int need=292;
 bool minimum=false;
 Row one{weight,false};
 for(int np:{496,528}){
  Result r=ten(np);
  if(!quiet){
   cout<<"coset "<<weight<<"."<<id<<", quadratic of weight "<<np<<": corrections "<<r.zero;
   if(r.zero)cout<<", least h "<<r.minh<<", L=0 margin "<<r.zeroMargin;
   cout<<", within the affine limit "<<r.aff<<", hyperplanes "<<r.trials;
   if(r.trials)cout<<", affine margin "<<r.affMargin;
   cout<<endl;
  }
  need=max(need,max(threshold(r.zeroMargin),threshold(r.affMargin)));
  (np==496?one.h528:one.h496)=r.minh;          // the level T=0 has 1024-np points
  one.zero=min(one.zero,r.zeroMargin);
  one.aff=min(one.aff,r.affMargin);
  one.affClasses|=r.aff>0;
  if(np==496){
   // A correction K with h=66 occurs only when K+T*lambda has weight 232 for some affine
   // lambda. A translate of that word lies in the coset itself, which is checked
   // explicitly above. A word of weight 232 is the minimum model.
   minimum=r.light>0;
   assert(minimum||weight!=232);
   if(minimum){
    assert(r.zero==2&&r.light==2&&r.aff==2&&r.trials==4092&&r.lightTotal==232&&r.witness==2);
    if(weight==232){cost232=r.zeroMargin+ceiling(496);aff232=r.affMargin;}
    else assert(r.zeroMargin+ceiling(496)==cost232&&r.affMargin==aff232);
    minimal.push_back(to_string(weight)+"."+to_string(id));
   }
  }
  if(np==528){
   assert(r.light==0);
   if(minimum)assert(r.aff==0&&r.minh==110);
  }
 }
 if(!quiet){
  if(minimum&&weight!=232)cout<<"coset "<<weight<<"."<<id<<" contains a word of weight 232"<<endl;
  cout<<"coset "<<weight<<"."<<id<<" is excluded for every core weight from "<<need<<endl;
 }
 // A class of weight beta is excluded at its own weight when the threshold is at most beta.
 if(weight>=292)assert(need<=weight);
 if(need>292)late.push_back(to_string(weight)+"."+to_string(id)+" from "+to_string(need));
 worst=max(worst,need);
 one.minimum=minimum;one.need=need;
 Row* row=nullptr;
 for(auto& t:table)if(t.weight==weight&&t.minimum==minimum)row=&t;
 if(!row){table.push_back(Row{weight,minimum});row=&table.back();}
 row->classes++;
 row->h528=min(row->h528,one.h528);row->h496=min(row->h496,one.h496);
 row->zero=min(row->zero,one.zero);row->aff=min(row->aff,one.aff);
 row->affClasses+=one.affClasses;row->need=max(row->need,one.need);
}
string shown(int v){return v==INT_MAX?"none":to_string(v);}
void summary(){
 int total=0;
 for(auto& t:table){
  total+=t.classes;
  cout<<"weight "<<t.weight<<(t.minimum&&t.weight!=232?", in the minimum coset":"")
      <<": classes "<<t.classes<<", least h "<<shown(t.h528)<<" on 528 points and "
      <<shown(t.h496)<<" on 496 points, least L=0 margin "<<shown(t.zero)
      <<", classes within the affine limit "<<t.affClasses<<", least affine margin "
      <<shown(t.aff)<<", largest threshold "<<t.need<<endl;
 }
 cout<<"cosets tested: "<<total<<endl;
}
// The arithmetic of fixedrad_uniform.md for core weights beta = 292, 296, ..., 340.
void uniform(){
 for(int beta=292;beta<=340;beta+=4){
  int drop=224*(beta-292);
  int Rmax=22272-drop;
  assert(residual(528,496)-drop==Rmax);
  int a2=360-beta;                       // twice the least number of D' ones outside B
  assert(a2>=0);
  assert(192*128+224*20>Rmax);           // d>0 and D'=0
  assert(192*96+224*20>Rmax);            // d>=96
  assert(19136+96*a2>Rmax);              // d=64 and D' nonzero
  if(beta>=300)assert(96*a2+224*66>Rmax);// D' nonzero is impossible
  else{
   // D' nonzero forces the minimum model.
   int amax=(Rmax-224*66)/192;
   assert(2*amax+beta-128<260);
   // Level of weight 528: the least level weight 110 of the minimum coset is too large.
   assert(224*110>residual(528,528)-drop&&224*110>residual(496,528)-drop);
   // Level of weight 496: both corrections have h=66, and the margin was taken with a=0.
   int excess=aff232+96*a2+drop;
   cout<<"D' nonzero at core weight "<<beta<<": least excess "<<excess<<endl;
   assert(excess>0);
  }
 }
 // Control: at w=464 the L=0 inequality does not exclude the minimum coset.
 int old=136*496+63488-112*464-256;
 cout<<"control: minimum coset, L=0, least cost "<<cost232<<" against "<<old<<" at w=464 and "
     <<ceiling(496)<<" at w=584"<<endl;
 assert(cost232<=old&&cost232>ceiling(496));
}
// Transform bound: with mu the least weight in the coset, every transform value satisfies
// |W| <= n'+2h-2mu on a level of n' points, where n' is the weight of the quadratic.
// Values are 4 modulo 8, so a bound below 28 contradicts Parseval.
void transformBound(){
 for(int np:{496,528}){
  assert(20*20<np&&28*28>np);
  int hmax292=(ceiling(np)-80*np-1024)/224;      // cap on h at beta=292, L=0
  for(int mu=304;mu<=340;mu+=4)for(int beta=mu;beta<=340;beta+=4){
   int cap=hmax292-(beta-292);
   int floorh=mu+14-np/2;                        // from n'+2h-2mu >= 28
   bool feasible=floorh<=cap;
   assert(feasible==(mu+beta<=(np==496?635:659)));
  }
 }
 cout<<"transform bound: L=0 needs mu+beta<=635 for n=496 and mu+beta<=659 for n=528"<<endl;
}
int main(int argc,char** argv){
 quiet=argc>1&&string(argv[1])=="summary";
 int p=0;
 for(int i=1;i<64;i++)if(wt(i)==2){
  for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;
  p++;
 }
 assert(p==15);
 assert(ceiling(496)==65280&&ceiling(528)==69632);
 assert(residual(496,496)==17408&&residual(496,528)==14336);
 assert(residual(528,496)==22272&&residual(528,528)==19200);
 run(232,1);run(260,1);run(264,1);run(268,1);
 for(int i=1;i<=3;i++)run(272,i);
 for(int i=1;i<=2;i++)run(276,i);
 for(int i=1;i<=3;i++)run(280,i);
 for(int i=1;i<=5;i++)run(284,i);
 for(int i=1;i<=16;i++)run(288,i);
 for(int i=1;i<=NCL292;i++)run(292,i);
#ifdef WITH296
 for(int i=1;i<=NCL296;i++)run(296,i);
#endif
#ifdef WITH300
 for(int i=1;i<=NCL300;i++)run(300,i);
#endif
#ifdef WITH304
 for(int i=1;i<=NCL304;i++)run(304,i);
#endif
 summary();
 uniform();
 transformBound();
 cout<<"classes with a correction of level weight 66, all in the minimum coset:";
 for(auto& t:minimal)cout<<" "<<t<<";";
 cout<<endl<<"classes with threshold above 292:";
 for(auto& t:late)cout<<" "<<t<<";";
 cout<<endl<<"largest threshold "<<worst<<endl;
 return 0;
}
}
int main(int argc,char** argv){return Cosets::main(argc,argv);}
