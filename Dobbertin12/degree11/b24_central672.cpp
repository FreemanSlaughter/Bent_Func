// Cut 15 of b24. See b24_joint672.md.
#include "corevolume672.cpp"

// The first two axes are x1,x2 and the last is the common radical direction.
// Restrict F_0 = K + G_0 to the 15-dimensional space x1 x2 Q.
extern "C" int central(const int *p, int E, int *least) {
    L g[8], basis[15], moving=0;
    for(int i=0; i<8; ++i) g[i]=divsq(p[i]);
    // Coefficients are indexed by *complements* of four-sets.
    for(int i=0; i<70; ++i) if(!(list4[i]&128)) moving|=L(1)<<i;
    int n=0;
    for(int i=2; i<8; ++i) for(int j=2; j<i; ++j)
        basis[n++]=volume4(1,2,1<<i,1<<j);
    assert(n==15);
    int count=0;
    *least=999;
    L K=g[0];
    for(int v=0; v<32768; ++v) {
        if(v) K^=basis[__builtin_ctz(v)];
        int sum=0, w[8];
        for(int j=0; j<8; ++j) {
            w[j]=wt(K^g[j]);
            sum+=costw[half(p[j])][w[j]];
        }
        if(sum>E) continue;
        ++count;
        assert(!(K&moving));
        for(int mask=1; mask<256; ++mask) {
            int active=0, rest=0;
            for(int j=0; j<8; ++j) {
                if((mask>>j)&1) active+=w[j]<=24 ? 32 : max(40,w[j]);
                else rest+=w[j];
            }
            *least=min(*least,rest+max(active,128));
        }
    }
    return count;
}
