// Finite checks for the 58-variable example. C++17, no external dependencies.
// Compile with c++ -std=c++17 -O3 verify58.cpp -o verify58 && ./verify58
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using namespace std;
constexpr int h = 7, n = 2*h, sizeV = 1<<n;
using Matrix = array<int,n>;
using Profile = array<int,n+1>;
using Counts = array<int64_t,h+1>;
constexpr Matrix L[2] = {
  {2283,588,9246,923,15707,14713,9585,15231,11244,3706,8362,976,16300,12730},
  {6728,15910,4764,6617,10977,10110,9749,14500,2006,7447,3785,16367,5766,7626}
};

void require(bool ok) {
    if (!ok) throw runtime_error("failed finite check");
}
int first(int x) { return __builtin_ctz(unsigned(x)); } // x nonzero
int parity(int x) { return __builtin_parity(unsigned(x)); }
int multiply(int x,int y) { // F_2[z]/(z^7+z+1)
    int product=0;
    for (;y;y>>=1) {
        if (y&1) product ^= x;
        x <<= 1;
        if (x&128) x ^= 131;
    }
    return product;
}
int phi(int v) {
    const int x=v>>h, y=v&127;
    return parity(x&multiply(multiply(y,y),y));
}

// Row reduction over the binary field, pivot in least nonzero bit.
struct Echelon {
    Matrix rows{};
    int rank=0;
    void add(int row) {
        while (row && rows[first(row)]) row ^= rows[first(row)];
        if (row) {
            rows[first(row)]=row;
            ++rank;
        }
    }
    // Compute a basis of the kernel with all disallowed coordinates zero.
    // Rows have already been masked by allowed.
    int kernel(int allowed, Matrix& out) const {
        int d=0;
        for (int j=0;j<n;++j) if ((allowed>>j&1) && !rows[j]) {
            int v=1<<j;
            for (int k=j-1;k>=0;--k) if (parity(rows[k]&v)) v |= 1<<k;
            out[d++]=v;
        }
        return d;
    }
};

int omega[sizeV];       // omega(a,b) = parity(omega[a] & b)
Matrix T[sizeV];        // T[a][j] encodes the covector T(a,e_j,-)
int contract(int a,int b) {
    int row=0;
    for (;b;b &= b-1) row ^= T[a][first(b)];
    return row;
}

int pivots[h], basis[h];
Counts nodes;
void extend(int depth,int allowed) {
    ++nodes[depth];
    if (depth==h) return;
    // Build a reduced echelon basis from the rightmost pivot to the leftmost.
    // allowed is exactly the set of nonpivot columns right of this pivot.
    int p=pivots[depth], slot=1<<p, mask=allowed|slot;
    Echelon constraints;
    for (int j=0;j<depth;++j) {
        constraints.add(omega[basis[j]] & mask);
        for (int k=0;k<j;++k)
            constraints.add(contract(basis[j],basis[k]) & mask);
    }
    Matrix free{};
    int d=constraints.kernel(mask,free), pos=0;
    while (pos<d && !(free[pos]&slot)) ++pos;
    if (pos==d) return; // no row with pivot bit 1
    swap(free[d-1],free[pos]);
    for (int j=0;j<d-1;++j) if (free[j]&slot) free[j] ^= free[d-1];
    if (depth+1<h)
        for (int j=pivots[depth+1]+1;j<p;++j) allowed |= 1<<j;
    // All solutions with pivot bit 1, in binary reflected Gray order.
    int row=free[d-1];
    for (int j=0;j<(1<<(d-1));++j) {
        if (j) row ^= free[first(j)];
        basis[depth]=row;
        extend(depth+1,allowed);
    }
}

void check(int idx) {
    const auto& linear=L[idx];
    Echelon columns;
    for (int x:linear) columns.add(x);
    require(columns.rank==n);
    // Check that the field cubing map is a permutation.
    array<bool,128> seen{};
    for (int y=0;y<128;++y) {
        int cube=multiply(multiply(y,y),y);
        require(!seen[cube]);
        seen[cube]=true;
    }
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        int row=0;
        for (int k=0;k<n;++k) {
            int a=linear[i], b=linear[j], c=linear[k];
            int value=phi(a)^phi(b)^phi(c)^phi(a^b)^phi(a^c)^phi(b^c)^phi(a^b^c);
            row |= value<<k;
        }
        T[1<<i][j]=row;
    }
    Profile ranks{}, shifted{};
    int xSubspace[sizeV]={};
    for (int a=1;a<sizeV;++a) {
        int bit=first(a), rest=a&(a-1);
        omega[a]=omega[rest]^(1<<(n-1-bit));
        xSubspace[a]=xSubspace[rest]^linear[bit];
        Echelon ordinary, translated;
        for (int j=0;j<n;++j) {
            T[a][j]=T[rest][j]^T[1<<bit][j];
            ordinary.add(T[a][j]);
            translated.add(T[a][j]^(1<<(n-1-j)));
        }
        require(ordinary.rank==((xSubspace[a]&127) ? 12 : 6));
        ++ranks[ordinary.rank];
        ++shifted[translated.rank];
    }
    require(shifted[8]==idx);
    int radical=0;
    for (int a=1;a<sizeV;++a) if (!(xSubspace[a]&127)) {
        bool orthogonal=true;
        for (int b=1;b<sizeV;++b) if (!(xSubspace[b]&127)) {
            if (parity(omega[a]&b)) orthogonal=false;
            require(contract(a,b)==0);
            if (a!=b) require(omega[a]!=omega[b]);
        }
        if (orthogonal) ++radical;
    }
    require(radical==1);
    nodes.fill(0);
    for (int selector=0;selector<(1<<h);++selector) {
        // A Lagrangian has one reduced-echelon pivot in every
        // antidiagonal pair. Two pivots in a pair would have pairing 1.
        int count=0, allowed=0;
        for (int p=n-1;p>=0;--p) {
            if (bool(selector>>min(p,n-1-p)&1)==(p>=h)) pivots[count++]=p;
            else if (!count) allowed |= 1<<p;
        }
        require(count==h);
        extend(0,allowed);
    }
    cout<<"Block "<<idx+1<<"\n";
    for (auto profile:{ranks,shifted}) {
        for (int r=0;r<=n;++r) if (profile[r]) cout<<r<<":"<<profile[r]<<" ";
        cout<<"\n";
    }
    cout<<"Partial bases by depth";
    for (auto c:nodes) cout<<" "<<c;
    cout<<"\n";
    require(nodes[h]==0);
}
int main() {
    check(0);
    check(1);
    cout<<"All finite checks passed.\n";
}
