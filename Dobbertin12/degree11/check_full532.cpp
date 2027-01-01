#define main oldmain
#include "check_cells532.cpp"
#undef main
#include "channel532.hpp"
struct choice{int h,a,f,c;};
b q,aff[512],flat[8],P;
int off[8],normals[8],anchors,tuples,tests,failed,extra;
int penalty(b *R,b *M,b *K,b D){
 int u[1024]={},p=0;
 for(int e=0;e<4;e++){
   b X=R[e]&~M[e],F=K[e]; if(e==3)F^=~D;
   for(int y=0;y<256;y++)if(X[y]){p++;u[256*e+y]=1-2*F[y];}
 }
 for(int s=1;s<1024;s*=2)for(int k=0;k<1024;k+=2*s)for(int i=k;i<k+s;i++){
   int a=u[i],b=u[i+s];u[i]=a+b;u[i+s]=a-b;
 }
 int t=0;for(int x:u)t+=max(0,abs(x)-16);
 return 64*p-4*t;
}
void test(choice J[4],int cost){
 tuples++;
 b R[4],M[4],K[4];int t=0;
 for(int e=0;e<4;e++){
   R[e]=J[e].a?~q:q;t+=R[e].count();
   K[e]=P^aff[J[e].f]^flat[J[e].h];
 }
 for(int l=1;l<=7;l++)for(int a=0;a<2;a++){
   int v=normals[l],n=0;
   for(int e=0;e<4;e++){
     M[e]=Y[v];if(a^(e==3)^__builtin_parity(J[e].h&l))M[e].flip();
     n+=(R[e]^M[e]).count();
   }
   assert(n==528||n==496);
   int rem=152*n+63232-112*532-16*512-96*t-cost;
   if(rem<192*32)continue;
   // Extend the prescribed polar on the exceptional hyperplane.
   int z=0;while((flat[z]&M[3]).any())z++;
   b B=flat[z];
   for(int i=0;i<512;i++)if(i<(i^v)){
     b D=(B^aff[i])&~M[3];int d=D.count();
     if(192*d>rem)continue;
     int I=(D&~R[3]).count(),j=(D&~R[3]&K[3]).count();
     int r=rem-224*(J[3].c-j)-192*d-32*(I-j);
     if(r<0)continue;
     tests++;int delta=penalty(R,M,K,D);
     if(delta<=r){
       extra++;
       // Translate D+H from M=0 to M=1, ignoring a common affine sign.
       int zflip=v&(-v);
       Vec O{},ogap{};
       for(int e=0;e<4;e++)for(int y=0;y<256;y++)if(!R[e][y]&&M[e][y]){
         bool u=flat[J[e].h][y]^flat[J[e].h][y^zflip]^(e==3&&D[y^zflip]);
         O[256*e+y]=1-2*(K[e][y]^u);
         ogap[256*e+y]=36-8*K[e][y];
       }
       if(dual(O,ogap,0,r-delta)>r-delta)continue;
       failed++;
     }
   }
 }
}
void start(choice a,int g,int o){
 anchors++; P=A^eval(g).first;
 int bound=29632-6144-192*(3*o-1);
 vector<choice> rest;
 for(int h=0;h<8;h++)for(int s=0;s<2;s++)for(int f=0;f<512;f++){
  int c=((P^flat[h]^aff[f])&(s?q:~q)).count();
  if(c>=a.c&&224*(2*a.c+c)<=bound)rest.push_back({h,s,f,c});
 }
 for(auto x:rest)for(auto y:rest){
    if(224*(a.c+x.c+y.c)>bound)continue;
    int h=a.h^x.h^y.h,s=a.a^x.a^y.a;
    int w=off[a.h]+off[x.h]+off[y.h]+off[h]-max({off[a.h],off[x.h],off[y.h],off[h]});
    int cost=224*(a.c+x.c+y.c)+192*(w-1);
    int t=(a.a+x.a+y.a+s)/2;
    if(cost+6144>29632-3072*t)continue;
    for(int z=0;z<512;z+=256){
      int f=z^a.f^x.f^y.f;
      int c=((P^flat[h]^aff[f])&(s?q:~q)).count();
      choice J[4]={a,x,y,{h,s,f,c}};
      test(J,cost);
    }
 }
}
int main(){
 init();setup(9);q=Q^Y[255];
 for(int i=0;i<512;i++)aff[i]=(i>=256?~Y[i&255]:Y[i]);
 struct seed{b F;int g,f;};
 vector<seed> list[2];
 for(auto &p:orbs){
   auto word=eval(p[0]).first^A;
   for(int i=0;i<512;i++)for(int a=0;a<2;a++){
     b F=(word^aff[i])&(a?q:~q);
     if(F.count()<=45)list[a].push_back({F,p[0],i});
   }
 }
 int count=0;
 for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((i^j)>j)for(int k=j+1;k<256;k++){
  if(min({k^i,k^j,k^j^i})<k)continue;
  count++;int o=128;
  // All eight cosets of the current orthogonal complement.
  for(int t=0;t<8;t++){
    normals[t]=((t&1)?i:0)^((t&2)?j:0)^((t&4)?k:0);
    flat[t]=((t&1)?Y[i]:~Y[i])&((t&2)?Y[j]:~Y[j])&((t&4)?Y[k]:~Y[k]);
    off[t]=(flat[t]&~A).count();o=min(o,off[t]);
  }
  assert(o>=16);
  for(int t=0;t<8;t++)for(int a=0;a<2;a++){
    b b0=flat[t]&(a?q:~q);assert(b0.count()<=24);
    int nmax=(29632-6144-192*(o*3-1))/672;
    for(const auto &s:list[a]){
       int m=(s.F^b0).count();
       if(m<=nmax)start({t,a,s.f,m},s.g,o);
    }
  }
 }
 assert(count==97155);
 cout<<"anchors "<<anchors<<" tuples "<<tuples<<" tests "<<tests<<" extra "<<extra<<" failed "<<failed<<endl;
 assert(!failed);
}
