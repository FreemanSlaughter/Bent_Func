// Cover the 44-bit phase space by fibres of an invariant quotient.
// See family712.md. Input is one GENERATORS record from cubictop704.
// The first output line is h and a basis of the tail in 55-bit masks.
// Later lines are lifts of quotient representatives.
#define main generator_main
#include "gen_fp704.cpp"
#undef main
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==2||(argc==3&&string(argv[2])=="--audit"));
    prepare();int k=atoi(argv[1]);assert(0<k&&k<=44);
    // Use the least monomial of each vector, or the last k vectors for k >= 11.
    // Only invariance and independence matter for correctness.
    Basis V;
    for(int i=0;i<44;i++)if(k>=11 ? i>=44-k : terms[low(canonical[i])] >=(1<<k))V.add(bit(i));
    for(int j=0;j<(int)V.v.size();j++)for(auto&f:transforms)V.add(act(f,V.v[j]));
    int h=V.v.size();assert(h>0&&h<44);
    for(U x:V.v)for(auto& f:transforms)V.coords(act(f,x));
    cout<<h;for(U x:V.v)cout<<' '<<act(canonical,x);cout<<endl;
    cerr<<"tail "<<h<<endl;
    int d=44-h;
    vector<int>b;
    for(int i=0;i<44;i++)if(V.add(bit(i)))b.push_back(i);
    vector<M> L;
    for(auto&f:transforms){
       M g={};for(int j=0;j<d;j++)g[j]=V.coords(f[b[j]])>>h;
       g[44]=(V.coords(f[44]^bit(44))>>h)|bit(44);
       L.push_back(g);
    }
    // The first h coordinates now span V. Find an invariant flag on
    // the quotient and embed its d coordinates at the top of a 44-bit word.
    Basis C;seq.clear();
    while(C.v.size()<d){
       Basis best;
       for(int i=0;i<d;i++){
          Basis H=C;if(!H.add(bit(i)))continue;
          for(size_t j=C.v.size();j<H.v.size();j++)for(auto&f:L)H.add(act(f,H.v[j]));
          if(best.v.empty()||H.v.size()<best.v.size())best=H;
       }
       C=best;seq.push_back(44-C.v.size());
    }
    reverse(C.v.begin(),C.v.end());
    auto enc=[&](U x){
       U y=C.coords(x&(bit(44)-1)),z=x&bit(44);
       for(;y;y&=y-1)z|=bit(43-low(y));
       return z;
    };
    // Lift every summand, including non-coordinate basis vectors.
    M saved=canonical;canonical={};
    Basis check;
    for(int i=0;i<h;i++)assert(check.add(act(saved,V.v[i])));
    for(int i=0;i<d;i++)for(U z=C.v[i];z;z&=z-1)canonical[h+i]^=saved[b[low(z)]];
    for(int i=h;i<44;i++)assert(check.add(canonical[i]));
    // Check the quotient action on the lifts, including its affine offset.
    for(auto&f:L){
       M g={};for(int i=0;i<d;i++)g[h+i]=enc(act(f,C.v[i]));
       g[44]=enc(f[44]);
       for(int x:seq)for(int i=x;i<44;i++)assert(!(g[i]&(bit(x)-1)));
       const auto& orig=transforms[&f-L.data()];
       for(int i=h;i<=44;i++){
           U x=i==44?bit(44):0;
           if(i<44)for(U z=C.v[i-h];z;z&=z-1)x^=bit(b[low(z)]);
           U y=act(orig,x)^(x&bit(44));
           assert((V.coords(y)>>h)==([&](){
               U v=0;for(U z=g[i]&(bit(44)-1);z;z&=z-1)v^=C.v[low(z)-h];
               return v;
           })());
       }
       f=g;
    }
    cerr<<"flag";for(int a:seq)cerr<<" "<<a;cerr<<endl;
    if(argc==3){
       // Deterministic quotient samples for an independent rank comparison.
       mt19937_64 sample(83519);
       cout<<0<<'\n';
       for(int j=0;j<64;j++)cout<<act(canonical,sample()&(bit(44)-1))<<'\n';
       return 0;
    }
    large=true;cover(move(L),h,0,1);
    assert(countAll==bit(d));cerr<<"prefixes "<<countR<<endl;
}
