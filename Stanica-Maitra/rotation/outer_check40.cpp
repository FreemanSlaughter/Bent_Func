// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Compare the magnitude-40 outer loop with direct polynomial substitution,
// all 19 table slices, and the signed changes on the five triple orbits.
// Compile with g++ -O3 -march=native -std=c++20 outer_check40.cpp -o outer_check40
// Run with ./outer_check40 family-input.in
#define main search_main
#include "family12.cpp"
#undef main
#include <fstream>
#include <vector>
#include <cstring>

struct Term {W mask; U a,v;};

// Retain the first independent B columns, then the first independent A
// columns, by reducing on the high bit of each truth table.
struct Triple {
    Mask basis[18]={};
    void init(const Mask v[61][19],int j){
        Mask piv[128]={};
        int rank=0;
        auto insert=[&](Mask u){
            Mask original=u;
            for(int k=127;k>=0;k--)if((u>>k)&1){
                if(!piv[k]){
                    assert(rank<18);
                    piv[k]=u;
                    basis[rank++]=original;
                    return;
                }
                u^=piv[k];
            }
        };
        for(int i=26;i<56;i++)insert(v[i][j]);
        assert(rank==4);
        for(int i=1;i<26;i++)insert(v[i][j]);
        assert(rank==18);
    }
    Mask decode(U x) const {
        assert(x<(1U<<18));
        Mask u=0;
        for(int k=0;k<18;k++)if((x>>k)&1)u^=basis[k];
        return u;
    }
    void verify(int i,Mask fixed,Mask origin) const {
        const auto &s=weight3::s[i];
        assert((origin^decode(s.idx))==fixed);
        W expected=0;
        for(U b=0;b<16;b++){
            Mask row=fixed^decode(b);
            int m=0;
            for(int k=0;k<128;k++)m+=((row>>k)&1)?-1:1;
            for(int t=0;t<4;t++)if(m==16*t-24)
                expected|=W(1)<<(16*t+(b^(s.idx&15)));
        }
        assert(expected==s.accepted[s.idx>>4]);
    }
};

int main(int argc,char **argv){
    assert(argc==2 && freopen(argv[1],"r",stdin));
    init();prepare();
    std::ifstream f(argv[1]);
    int q,c,d,n;
    f>>q>>c>>d>>n;
    assert(q==header[0] && c==header[1] && d==header[2] && n==nt);
    for(int i=0;i<nt;i++){
        for(int h:targets[i]){int x;f>>x;assert(x==h);}
        for(int h:choices[i]){int x;f>>x;assert(x==h);}
    }
    Mask v[61][19];
    for(auto &r:v)for(auto &x:r){W a,b;f>>a>>b;x=a|(Mask(b)<<64);}
    f>>n;
    std::vector<Term> p(n);
    for(auto &t:p){W a,b;f>>t.mask>>a>>b;t.a=U(a);t.v=U(b);}
    assert(f);
    U aff[6][26]={};
    if(f>>n){
        assert(n==nsy);
        for(int i=0;i<n;i++)for(auto &x:aff[i])f>>x;
        assert(f);
    }else assert(nsy==0);
    constexpr int triple[5]={3,5,6,8,9};
    Triple triples[5];
    for(int i=0;i<5;i++)triples[i].init(v,triple[i]);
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
                for(int i=0;i<30;i++)if((b>>i)&1)
                    for(int j=0;j<30;j++)if(i!=j && ((b>>j)&1))B[i][j]^=term.v;
            }
        }
        assert(!std::memcmp(cur.u,r.u,sizeof(r.u)) && !std::memcmp(cur.q,r.q,sizeof(r.q)));
        assert(!std::memcmp(B,Q,sizeof(B)));
        for(int j=0;j<19;j++){
            Mask t=v[0][j];
            for(int k=0;k<25;k++)if((x>>k)&1)t^=v[1+k][j];
            assert(t==e[0][j]);
            for(int i=0;i<5;i++)if(triple[i]==j)triples[i].verify(i,t,v[0][j]);
        }
        for(int i=0;i<nsy;i++){
            U y=aff[i][25];
            for(int k=0;k<25;k++)if((x>>k)&1)y^=aff[i][k];
            assert(y==transforms[i][25]);
        }
    };
    int samples=0;
    // Advance only the outer state; never invoke the search.
    for(U i=0;i<(1U<<25);i++){
        if(i)advance(i);
        if(i<8 || !(i&(i-1)) || !((i+1)&i) || i%413489==12193){
            checkstate(i^(i>>1));++samples;
        }
    }
    printf("Q=%d C=%d D=%d sampled %d outer states, %d slices, %d signed changes, %d symmetry images\n",
            q,c,d,samples,19*samples,80*samples,nsy*samples);
}
