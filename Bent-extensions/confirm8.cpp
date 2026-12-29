// Independent rank check on all 2^28 matrices in count8.cpp.
// No Hadamard transform is used to check existence of a completion.
#define main count_main
#include "count8.cpp"
#undef main
#include <random>

bool full(U x) {
    unsigned rows[8]={};
    for(int i=0;i<8;++i) for(int j=i+1;j<8;++j) {
        U b = !!(bit[i][j] & x);
        rows[i] |= b<<j;
        rows[j] |= b<<i;
    }
    for(int i=0;i<8;++i) {
        int j=i;
        while(j<8 && !(rows[j]>>i&1u)) ++j;
        if(j==8) return false;
        swap(rows[i],rows[j]);
        for(j=i+1;j<8;++j) if(rows[j]>>i&1u) rows[j]^=rows[i];
    }
    return true;
}
int main() {
    indexing();
    auto a = rank_table();
    for(U i=0;i<4*Q;++i) check(full(i)==a[i]);
    cout << "All 268435456 matrices agree with Gaussian elimination." << endl;
    U A = identity_block();
    for(U B : {companion(0,4,3),companion(0,4,9),companion(0,4,15),
               companion(0,4,5),companion(0,2,3)|companion(2,2,3)}) {
        vector<bool> good(Q);
        vector<U> ids;
        for(U i=0;i<Q;++i) {
            U x=i*4;
            if(a[x] && a[x^A] && a[x^B] && a[x^A^B]){
                good[i] = true;
                ids.push_back(i);
            }
        }
        mt19937 rng(317);
        shuffle(ids.begin(),ids.end(),rng);
        for(auto c:ids) {
            bool pass=false;
            for(auto d:ids) if(good[c^d]) {pass=true; break;}
            check(pass);
        }
        cout << "Every one of " << ids.size() << " triples has an explicit completion." << endl;
    }
}
