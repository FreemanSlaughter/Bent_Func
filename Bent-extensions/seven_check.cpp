// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Inspect all normalized seven-coordinate cubics with zero divided square.
#include <array>
#include <cstdio>
#include <vector>
#include <algorithm>
using namespace std;

using Bits = unsigned;
using Polar = array<Bits,7>;
Bits wedge[128][128];

void build_wedges() {
    // Binary coefficients of every quadratic evaluated as a second difference.
    for(Bits a=0;a<128;++a) for(Bits b=0;b<128;++b) {
        int k=0;
        for(Bits i=1;i<128;i*=2) for(Bits j=2*i;j<128;j*=2) {
            if((bool(a&i)&&bool(b&j)) != (bool(a&j)&&bool(b&i)))
                wedge[a][b] |= 1u<<k;
            ++k;
        }
    }
}

bool nonzero_square(const vector<Bits>& terms) {
    // Six-subsets are indexed by their missing variable.
    Bits s=0;
    for(Bits a:terms) for(Bits b:terms) if(a<b && !(a&b)) s ^= 127u^(a|b);
    return s!=0;
}

int inspect(const vector<Bits>& terms) {
    Polar T[128]={};
    Bits cubic[128]={};
    for(Bits m:terms) {
        for(Bits v=0;v<128;++v) if((v&m)==m) cubic[v]^=1;
        for(int i=0;i<7;++i) for(int j=0;j<7;++j)
            if(i!=j && (m>>i&1u) && (m>>j&1u))
                T[1u<<i][j] ^= m^(1u<<i)^(1u<<j);
    }
    // T[a][j] represents the functional T(a,e_j,-).
    for(Bits a=1;a<128;++a) {
        if(a&(a-1)) for(int j=0;j<7;++j)
            T[a][j]=T[a&-a][j]^T[a&(a-1)][j];
        if(T[a]==Polar{}) return 0;  // Proper support, already dealt with.
    }
    Bits piv[22]={};
    for(Bits a=1;a<128;++a) {
        Bits row[128]={};
        for(Bits b=1;b<128;++b) {
            row[b]=row[b&(b-1)]^T[a][__builtin_ctz(b)];
            if(row[b] || !(a<b && b<(a^b))) continue;
            // Ask for a quadratic correction on this two-space. RHS in bit 0.
            Bits eq=(wedge[a][b]<<1)^cubic[a]^cubic[b]^cubic[a^b];
            while(eq) {
                int i=31-__builtin_clz(eq);
                if(i==0) return 2;
                if(!piv[i]) {piv[i]=eq;break;}
                eq^=piv[i];
            }
        }
    }
    return 1;
}

int main() {
    build_wedges();
    vector<Bits> tail;
    for(Bits m=0;m<128;m+=2) if(__builtin_popcount(m)==3) tail.push_back(m);
    if(tail.size()!=20)return 1;
    int count[3]={};
    for(int r=1;r<=3;++r) for(Bits mask=0;mask<(1u<<20);++mask) {
        vector<Bits> terms;
        for(int j=0;j<r;++j)terms.push_back(1u | (6u<<(2*j)));
        for(Bits z=mask;z;z&=z-1)terms.push_back(tail[__builtin_ctz(z)]);
        if(!nonzero_square(terms))++count[inspect(terms)];
    }
    printf("Seven-coordinate lists with zero divided square: %d smaller support, "
           "%d full support correctable, %d full support uncorrectable\n",
           count[0],count[1],count[2]);
    return count[2]!=0;
}
