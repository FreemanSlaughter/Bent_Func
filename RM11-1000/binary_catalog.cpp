// Second enumeration, using only a binary Walsh matrix.
// Orbit 0 has fixed sign +1. Orbits 0..13 are supported on the slice s=0.
#include <iostream>
#include <vector>
#include <algorithm>
#include <bitset>
#include <cassert>
#include <cstdlib>
#include <string>
using namespace std;

int M[44][44];
int lhs[32768][44], rhs[32768][44];
bitset<400> ok[44][193];

int main() {
    for(auto &row:M) for(int &x:row) cin>>x;
    assert(cin);
    vector<int> init;
    for(int i=0;i<8192;i++) {
        int vals[44]={},peak=0;
        for(int j=0;j<44;j++) {
            vals[j]=M[j][0];
            for(int k=0;k<13;k++)
                vals[j]+=M[j][1+k]*(1-2*(i>>k&1));
            peak=max(peak,abs(vals[j]));
        }
        if(peak>48) continue;  // Average over four last frequencies.
        int index=init.size();
        init.push_back(i);
        for(int j=0;j<44;j++) for(int z=-96;z<=96;z++)
            if(abs(z+vals[j])<=48) ok[j][96+z].set(index);
    }
    assert(init.size()==387);
    // 30 remaining free signs. Compute sums for each half independently.
    for(int i=0;i<32768;i++) for(int j=0;j<44;j++) for(int k=0;k<15;k++) {
        lhs[i][j]+=M[j][14+k]*(1-2*(i>>k&1));
        rhs[i][j]+=M[j][29+k]*(1-2*(i>>k&1));
    }
    int count=0;
    for(int i=0;i<32768;i++) for(int j=0;j<32768;j++) {
        int z=lhs[i][0]+rhs[j][0];
        if(abs(z)>96) continue;
        auto possible=ok[0][96+z];
        for(int k=1;k<44 && possible.any();k++) {
            z=lhs[i][k]+rhs[j][k];
            if(abs(z)>96) { possible.reset(); break; }
            possible &= ok[k][96+z];
        }
        if(possible.none()) continue;
        for(size_t p=0;p<init.size();p++) if(possible.test(p)) {
            auto m=2ull*init[p]+(1ull<<14)*i+(1ull<<29)*j;
            auto bits=bitset<44>(m).to_string();
            reverse(bits.begin(),bits.end());
            cout<<bits<<"\n";
            count++;
        }
    }
    assert(count==12);
}
