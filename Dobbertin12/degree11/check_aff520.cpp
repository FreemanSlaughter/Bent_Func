// Weight 520 with nonconstant affine radical difference of F and biased T.
// Reuse the quadratic scans and the odd test of the weight-528 case.
#define AFF528_LIBRARY
#include "check_aff528.cpp"
namespace Case520 {
int m(int x){return (wt(x&63)+1)/2+int(bool(x&192))+int(bool(x&768))-2;}
int q(int x){return (m(x)+4)%2;}
int B(int x){return (m(x)+5)%4<2;}
int ceiling(int n){return 136*n+63488-112*520-256;}
// Check all hyperplanes L=0 for which a nonzero D' can still fit.
void nine(){
 int high=1<<30,low=high,rows=0,forms=0;
 auto d=basis<512>();Scan<8>S;
 for(int a=0;a<=3;a++)for(int b=0;b<=1;b++)for(int c=0;c<=b;c++){
  int l=(1<<a)-1+64*((1<<b)-1)+256*c;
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
   int room=(s==256?29440:26368)-9600;
   int cap=(room-20*224)/224;
   S.run(cap,[&](int k,auto g){
    forms++;for(int i=0;i<512;i++)g[i]*=S.Y[i];
    wh(g);
    int extra=64*s;
    for(int a:g)extra-=8*max(0,abs(a)-16);
    assert(extra>=0);
    int nz=extra+224*(k+20)+192*max(0,64-k);
    int z=384+extra+224*max(66,k+20);
    assert(nz>room&&z>room);
    int& best=s==256?high:low;
    best=min(best,min(nz,z)-room);
   });
  }
 }
 cout<<"Nine-bit restrictions "<<rows<<" quadratic corrections "<<forms
     <<" margins for 256,272 "<<high<<" "<<low<<endl;
}
// Three additional odd tests with truncated linear weights.
bool stronger(const Wide& L,const Wide& active,const Wide& signs,int room){
 array<int,512> v{},mask{};int k=0;
 for(int i=0;i<1024;i++)if(L[i]){
  mask[k]=!active[i];
  v[k]=mask[k]?2+16*signs[i]:-14;k++;
 }
 assert(k==512);
 auto W=v;wh(W);
 for(auto [cut,limit,c]:vector<tuple<int,int,int>>{{384,24,72},{448,20,56},{512,64,72}}){
  array<int,512> coef{};
  int rhs=c*(W[0]-512),den=0;
  for(int j=1;j<512;j++){
   int weight=clamp((abs(W[j])-cut)/32,0,limit);
   coef[j]=signum(W[j])*weight;
   rhs+=weight*(abs(W[j])-512);
  }
  wh(coef);
  for(int j=0;j<512;j++){
   int t=c+coef[j];
   if(!mask[j])rhs+=28*min(0,t);
   else den=max(den,signum(v[j])*t);
  }
  if(8*rhs>room*den)return true;
 }
 return odd(L,active,signs,room);
}
void ten(int nprime,bool minimum){
 auto d=basis<1024>();Scan<16>S;
 Wide active;
 for(int i=0;i<1024;i++){
  int x=d[i];
  int base=minimum? (1^((wt(x)&3)==3)^((wt(x)&4)==4)): B(x);
  int v=(minimum?(wt(x)>>1&1):q(x))^(nprime==528);
  S.A[i]=(1-v)*(1-2*base);S.Y[i]=v*(1-2*base);active[i]=v;
 }
 Wide T=active;wh(T);assert(T[0]==nprime);
 int limit=minimum?(nprime==496?88:74):(nprime==496?131:117);
 int first=1024,cnt=0,trials=0,late=0,fail=0;
 S.run(limit,[&](int h,auto g){
  first=min(first,h);cnt++;
  Wide W,r;
  for(int i=0;i<1024;i++)r[i]=g[i]*(S.A[i]+S.Y[i]), W[i]=g[i]*S.Y[i];
  wh(W);
  for(int b=1;b<1024;b++)for(int m=0;m<2;m++){
   int p=(nprime+(m?-T[b]:T[b]))/2;
   int n=512-nprime+2*p;
   assert(n==496||n==528);
   int base=112*(512+p-n)+224*h+(minimum?9600:0);
   if(base+80*p>ceiling(n))continue;
   trials++;
   int cost=base+144*p;
   for(int i=0;i<1024;i++)cost-=2*max(0,abs(W[i]+(m?-W[i^b]:W[i^b]))-32);
   if(cost>ceiling(n))continue;
   assert(!minimum);
   late++;Wide L;
   for(int i=0;i<1024;i++)L[i]=m^__builtin_parity(i&b);
   if(!stronger(L,active,r,ceiling(n)-cost))fail++;
  }
 });
 cout<<"T+L weight "<<nprime<<" cap "<<limit<<" min "<<(cnt?to_string(first):"none")<<" corrections "<<cnt
     <<" hyperplanes "<<trials<<" odd tests "<<late<<" unresolved "<<fail<<endl;
 assert(fail==0);

}
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 int t=0,w=0;
 for(int x=0;x<1024;x++)t+=Case520::q(x),w+=Case520::B(x);
 assert(t==496&&w==260);
 Case520::nine();
 for(bool minimum:{true,false}){
  cout<<"Using ten-bit weight "<<(minimum?232:260)<<endl;
  for(int nprime:{496,528})Case520::ten(nprime,minimum);
 }
}
