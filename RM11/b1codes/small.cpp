// Enumerate the block lemma in residue.md.  Use a C++20 compiler.
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#include <set>

template<int N> void transform(std::array<int,N>& a) {
    for (int bit=1; bit<N; bit*=2)
        for (int i=0; i<N; ++i)
            if ((i & bit)==0) {
                const int x=a[i], y=a[i+bit];
                a[i]=x+y;
                a[i+bit]=x-y;
            }
}

template<int k> void enumerate(std::set<int> expected) {
    constexpr int n=1<<k;
    constexpr int scale=1<<(k/2);
    int normalization=1;
    for(int i=1;i<n;i*=2) normalization |= 1<<i;
    int accepted=0;
    std::set<int> values;
    for (unsigned signs=0; signs<(1u<<n); ++signs) {
        if (signs & normalization) continue;
        if (k==4 && std::popcount(signs)%2) continue;
        std::array<int,n> s;
        for(int i=0;i<n;i++) s[i]=(signs>>i&1)? -1:1;
        auto hs=s;
        transform<n>(hs);
        for (unsigned mask=0;mask<(1u<<n);++mask) {
            // Sum(X) equals sum(s) + 4*popcount(mask) modulo 8.
            if ((hs[0]+4*std::popcount(mask)-scale)%(2*scale)) continue;
            std::array<int,n> y;
            for(int i=0;i<n;i++) y[i]=s[i]*((mask>>i&1)?5:1);
            transform<n>(y);
            bool valid=true;
            int dot=0;
            for(int i=0;i<n;i++){
                const int mag=y[i]<0?-y[i]:y[i];
                if(mag!=scale && mag!=5*scale) {valid=false;break;}
                dot += (y[i]<0 ? -1 : 1)*hs[i];
            }
            if (!valid) continue;
            assert(dot%scale==0);
            values.insert(dot/scale);
            ++accepted;
        }
    }
    assert(values==expected);
    std::cout<<"k = "<<k<<", normalized pairs = "<<accepted<<", L =";
    for(int value:values) std::cout<<" "<<value;
    std::cout<<"\n";
}

int main(){
#ifdef NDEBUG
#error Enable assertions
#endif
    enumerate<0>({1});
    enumerate<2>({4});
    enumerate<4>({4,16});
}
