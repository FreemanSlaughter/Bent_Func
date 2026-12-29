// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Count quadratic completions of every quadratic (8,3)-bent map.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using U = uint32_t;
using I = int64_t;
constexpr U Q = 1u << 26;   // size of Alt(8)/<A,B>
U bit[8][8] = {};
void check(bool ok) { if (!ok) throw runtime_error("consistency check failed"); }

void indexing() {
    // Bits 0 and 1 are (0,4),(0,5). Bits 0 through 6 are row zero.
    U b = 1;
    for (int j : {4,5,1,2,3,6,7}) {
        bit[0][j] = b;
        b <<= 1;
    }
    for (int i=1; i<8; ++i) for (int j=i+1; j<8; ++j) {
        bit[i][j] = b;
        b <<= 1;
    }
    check(b == 4*Q);
}

// Collect all perfect matchings. Each product has exactly one row-zero bit.
void matchings(U vertices, U mask, vector<U>& out) {
    if (vertices==0) { out.push_back(mask); return; }
    int i=0;
    while (!(vertices & (1u<<i))) ++i;
    vertices ^= 1u<<i;
    for (int j=i+1; j<8; ++j) if (vertices & (1u<<j))
        matchings(vertices ^ (1u<<j), mask | bit[i][j], out);
}

vector<uint8_t> rank_table() {
    vector<U> terms;
    matchings(255,0,terms);
    check(terms.size()==105);
    array<array<uint8_t,128>,128> dot{};
    for (U c=0; c<128; ++c) for (U r=0; r<128; ++r)
        for (U b=1; b<128; b<<=1) dot[c][r] ^= ((c & r & b)!=0);
    vector<uint8_t> nonsingular(4*Q);
    I total=0;
    for (U h=0; h<4*Q; h+=128) {
        U c=0;
        for (U t : terms) if ((h & t) == (t & ~127u)) c ^= (t & 127u);
        copy(dot[c].begin(), dot[c].end(), nonsingular.begin()+h);
        if (c) total+=64;
    }
    check(total == (I(4)*Q >> 16)*7*31*127);
    cout << "Nonsingular alternating matrices: " << total << endl;
    return nonsingular;
}

U identity_block() {
    U A=0;
    for (int i=0; i<4; ++i) A |= bit[i][4+i];
    return A;
}
// Place a transposed companion in the off-diagonal block starting at k.
// p encodes the coefficients below the leading term, in ascending order.
U companion(int k, int d, U p) {
    U B=0;
    for (int i=0; i<d-1; ++i) B |= bit[k+i][4+k+i+1];
    for (int j=0; j<d; ++j) if (p & (1u<<j)) B |= bit[k+d-1][4+k+j];
    return B;
}

void walsh(vector<I>& x) {
    for (U d=1; d<Q; d*=2) for (U j=0; j<Q; j+=2*d)
        for (U k=j; k<j+d; ++k) {
            I a=x[k], b=x[k+d];
            x[k]=a+b;
            x[k+d]=a-b;
        }
}
void run(const vector<uint8_t>& ok, U B, const char *name) {
    const U A=identity_block();
    check((A&3)==1 && (B&3)==2 && ok[A] && ok[B] && ok[A^B]);
    vector<I> x(Q);
    vector<U> triples;
    for (U i=0; i<Q; ++i) {
        U c=i<<2;
        if (ok[c] && ok[c^A] && ok[c^B] && ok[c^A^B]) {
            x[i]=1;
            triples.push_back(i);
        }
    }
    check(!triples.empty() && triples[0]!=0);
    walsh(x);
    check(x[0]==I(triples.size()));
    for (I& v : x) v *= v;
    walsh(x);
    check(x[0]==I(Q)*I(triples.size()));
    I sum=0;
    for (I y : x) {
        check(y>=0 && y<=x[0] && y%Q==0);
        sum+=y/Q;
    }
    check(sum==I(triples.size())*I(triples.size()));
    I lo=Q, hi=0, nlo=0, nhi=0, total=0;
    U imin=0, imax=0;
    for (U c : triples) {
        check(x[c]%(2*I(Q))==0);
        I count=x[c]/(2*I(Q));
        if (count<lo) { lo=count; nlo=0; imin=c; }
        if (count>hi) { hi=count; nhi=0; imax=c; }
        nlo += (count==lo);
        nhi += (count==hi);
        total+=count;
    }
    check(lo>0 && total%3==0);
    // Recount the two extrema by direct intersection.
    for (U i : {imin,imax}) {
        I n=0;
        for (U j : triples) {
            U t=(i^j)<<2;
            n += ok[t] && ok[t^A] && ok[t^B] && ok[t^A^B];
        }
        check(n*Q==x[i]);
    }
    cout << name << " " << triples.size() << " " << lo << " " << hi
         << " " << nlo << " " << nhi << " " << total/3
         << " " << imin << " " << imax << endl;
}
int main() {
    indexing();
    auto ok=rank_table();
    cout << "type triples min max #min #max 4-spaces argmin argmax" << endl;
    run(ok,companion(0,4,3), "x4+x+1");
    run(ok,companion(0,4,9), "x4+x3+1");
    run(ok,companion(0,4,15),"x4+x3+x2+x+1");
    run(ok,companion(0,4,5), "x4+x2+1");
    run(ok,companion(0,2,3)|companion(2,2,3),"2*(x2+x+1)");
    return 0;
}
