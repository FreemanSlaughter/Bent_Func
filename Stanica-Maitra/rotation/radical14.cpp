// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// This solver is invoked by radical14.py. Each 128-bit coefficient
// contains one bit for each of the 108 subcube weight conditions.
#include<cstdint>
#include<iostream>
#include<array>
#include<cassert>
#include<cmath>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
constexpr int N=58,M=35;
int n,l,d;
constexpr U one=1;
int bit(U x){return __builtin_ctzll(x);}
int bitw(W w){return U(w)?bit(U(w)):64+bit(U(w>>64));}
int pg[N];bool good[8192];

struct Polynomial{
 W lin[N],quad[N][N],cub[N][N][N];
} F,H,T;
struct QPoly{
 W c,lin[M],quad[M][M];
 // Fix outer variables. In the two projected polynomials no pure inner
 // cubic coefficient survives, and for T all inner pairs vanish too.
 void init(const Polynomial &P,U x,bool quadratic){
  c=0;for(int j=0;j<d;j++)lin[j]=P.lin[l+j];
  if(quadratic)for(int j=0;j<d;j++)for(int k=j+1;k<d;k++)quad[j][k]=P.quad[l+j][l+k];
  for(U s=x;s;s&=s-1){
    int i=bit(s); c^=P.lin[i];
    for(int j=0;j<d;j++)lin[j]^=P.quad[i][l+j];
    if(quadratic)for(int j=0;j<d;j++)for(int k=j+1;k<d;k++)quad[j][k]^=P.cub[i][l+j][l+k];
    for(U t=s&(s-1);t;t&=t-1){
      int j=bit(t); c^=P.quad[i][j];
      for(int k=0;k<d;k++)lin[k]^=P.cub[i][j][l+k];
      for(U r=t&(t-1);r;r&=r-1)c^=P.cub[i][j][bit(r)];
    }
  }
 }
 // Find the affine solution space modulo all quadratic coefficient vectors.
 int project(U &sol,U *ker,bool quadratic,int d){
   W pv[128]={}; U labels[128]={};
   if(quadratic)for(int j=0;j<d;j++)for(int k=j+1;k<d;k++){
    W w=quad[j][k];
    while(w){int i=bitw(w);if(!pv[i]){pv[i]=w;break;}w^=pv[i];}
   }
   int m=0;
   for(int j=0;j<d;j++){
    W w=lin[j];U z=one<<j;
    while(w){int i=bitw(w);if(!pv[i]){pv[i]=w;labels[i]=z;break;}w^=pv[i];z^=labels[i];}
    if(!w)ker[m++]=z;
   }
   W w=c; sol=0;
   while(w){int i=bitw(w);if(!pv[i])return -1;w^=pv[i];sol^=labels[i];}
   return m;
 }
 W eval(U x) const {
  W y=c;
  for(U s=x;s;s&=s-1){
   int i=bit(s);y^=lin[i];
   for(U t=s&(s-1);t;t&=t-1)y^=quad[i][bit(t)];
  }
  return y;
 }
 // Recover polynomial coefficients by interpolation in new coordinates.
 void compose(const QPoly &P,int m,U z,const U* basis){
   c=P.eval(z);
   for(int i=0;i<m;i++){
    lin[i]=c^P.eval(z^basis[i]);
    for(int j=0;j<i;j++)quad[j][i]=lin[i]^lin[j]^c^P.eval(z^basis[i]^basis[j]);
   }
 }
};
U n0,n1,n3;
void init(){
 int m,b;cin>>n>>l>>m>>b;d=n-l;assert(n<=N && d<=M);
 for(int i=0;i<n;i++)cin>>pg[i];
 while(b--){int a;cin>>a;good[a]=1;}
 while(m--){
  U r,w0,w1,h0,h1,t;cin>>r>>w0>>w1>>h0>>h1>>t;
  auto put=[&](Polynomial&P,W v){
   U s=r;int i=bit(s);s&=s-1;if(!s){P.lin[i]=v;return;}
   int j=bit(s);s&=s-1;if(!s){P.quad[i][j]=v;return;}
   int k=bit(s);P.cub[i][j][k]=v;
  };
  put(F,w0|(W(w1)<<64));put(H,h0|(W(h1)<<64));put(T,t);
 }

 assert(cin);
}

U ver[6],numcalls;
void test(U x){
 ++ver[0];
 // First check all cubic weight congruences
 W y=0;
 for(U r=x;r;r&=r-1){
  int i=bit(r);y^=F.lin[i];
  for(U t=r&(r-1);t;t&=t-1){
   int j=bit(t);y^=F.quad[i][j];
   for(U p=t&(t-1);p;p&=p-1)y^=F.cub[i][j][bit(p)];
  }
 }
 if(y)return;
 ++ver[1];
 cout<<x<<"\n";
}
U label(U *basis,U x){
 U s=0;
 for(U r=x;r;r&=r-1)s^=basis[bit(r)];
 return s;
}
void examine(QPoly &q,int m,U base,U *basis){
 ++numcalls;
 U sol=0,ker[M];
 if(!m){if(!q.c)test(base);return;}
 int k=q.project(sol,ker,true,m);
 if(k<0)return;
 if(k<m){
  QPoly r;
  U next[M];
  for(int j=0;j<k;j++)next[j]=label(basis,ker[j]);
  r.compose(q,k,sol,ker);
  examine(r,k,base^label(basis,sol),next);
 }else if(m>14){
  k=m-1;
  examine(q,k,base,basis);
  for(int j=0;j<k;j++)q.lin[j]^=q.quad[j][k];
  q.c^=q.lin[k];
  examine(q,k,base^basis[k],basis);
  q.c^=q.lin[k];
  for(int j=0;j<k;j++)q.lin[j]^=q.quad[j][k];
 }else{
   // Gray traversal, maintaining the contribution of higher bits
   // in each linear coefficient. Restore the final high-bit flip.
   n3+=one<<m;
   W z=q.c;
   if(!z)test(base);
   for(int i=1;i<(1<<m);i++){
    int t=bit(i);
    z^=q.lin[t];
    if(t)z^=q.quad[t-1][t];
    for(int j=0;j<t;j++)q.lin[j]^=q.quad[j][t];
    if(!z)test(base^label(basis,i^(i>>1)));
   }
   for(int j=0;j<m-1;j++)q.lin[j]^=q.quad[j][m-1];
 }
}
void search(U x){
 ++n0;
 U sol=0,ker[M];QPoly q;
 q.init(T,x,false);
 if(q.project(sol,ker,false,d)<0)return;
 ++n1;
 q.init(H,x,true);
 for(int i=0;i<d;i++)ker[i]=one<<(l+i);
 examine(q,d,x,ker);
}
int main(){
 init();
 int p=0;
 for(U i=0;i<(one<<l);i++){
   if(i)p^=pg[bit(i)];
   if(good[p])search(i^(i>>1));
 }
 cout<<n0<<" "<<n1<<" "<<ver[0]<<endl;
}
