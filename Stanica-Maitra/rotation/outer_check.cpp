// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Check direct polynomial substitution against sampled outer states.
// Compile with g++ -O3 -march=native -std=c++20 outer_check.cpp -o outer_check
// Run with ./outer_check family-input.in
#define main search_main
#include "family48.cpp"
#undef main
#include <fstream>
#include <vector>
#include <cstring>
#include <array>
struct Term{W mask;U a,v;};
int main(int argc,char **argv){
 assert(argc==2 && freopen(argv[1],"r",stdin));
 init();prepare();
 std::ifstream f(argv[1]);
 int q,c,d,n;
 f>>q>>c>>d>>n;
 assert(q==header[0] && c==header[1] && d==header[2] && n==nt);
 for(int i=0;i<2*nt;++i){U v;f>>v;}
 Mask v[61][19];
 for(auto &r:v)for(auto &x:r){W a,b;f>>a>>b;x=a|(Mask(b)<<64);}
 f>>n;
 std::vector<Term> p(n);
 for(auto &t:p){W a,b;f>>t.mask>>a>>b;t.a=U((a>>14)&3)|U((a>>17)*4);t.v=U(b);}
 auto checkstate=[&](U x){
   Coef r={};U B[32][32]={};
   for(auto &term:p)if((term.mask&0x1ffffff & ~x)==0){
      W b=term.mask>>25;
      if(!b){r.u[30]^=term.a;r.q[35]^=term.v;}
      else if(__builtin_popcountll(b)==1){
        int i=__builtin_ctzll(b);
        if(i<30)r.u[i]^=term.a;
        else assert(term.a==0);
        r.q[i]^=term.v;
      }else{
        assert(term.a==0 && !(b>>30) && __builtin_popcountll(b)==2);
        for(int i=0;i<30;i++)if((b>>i)&1)for(int j=0;j<30;j++)if(i!=j && ((b>>j)&1))B[i][j]^=term.v;
      }
   }
   assert(!std::memcmp(cur.u,r.u,sizeof(r.u)) && !std::memcmp(cur.q,r.q,sizeof(r.q)));
   assert(!std::memcmp(B,Q,sizeof(B)));
   for(int i:{0,18}){
     Mask t=v[0][i];
     for(int k=0;k<25;k++)if((x>>k)&1)t^=v[1+k][i];
     assert(t==e[0][i]);
   }
 };
 int samples=0;
 for(U i=0;i<(1U<<25);i++){
   if(i)advance(i);
   if(i<8 || !(i&(i-1)) || !((i+1)&i) || i%413489==12193){
     checkstate(i^(i>>1));++samples;
   }
 }
 printf("Q=%d C=%d D=%d sampled %d outer states, including all first transitions\n",q,c,d,samples);
}
