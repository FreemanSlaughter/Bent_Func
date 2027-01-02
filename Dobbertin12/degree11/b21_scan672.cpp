// Small fourth parts of the inactive word at a mixed b21 cut. See b21_672.md.
#include "corevolume672.cpp"

extern "C" int scan(int *p, U *out) {
    L g[8];
    int r[8];
    for (int i=0; i<8; ++i) {
        g[i]=divsq(p[i]);
        r[i]=half(p[i]);
    }
    set<L> done;
    auto test = [&](L K, int a) {
        int cost=0, w[8];
        for (int i=0; i<8; ++i) {
            w[i]=wt(K^g[i]);
            cost+=costw[r[i]][w[i]];
            if (cost>(a==16 ? 616 : 592)) return;
        }
        if (done.insert(K).second) {
            assert(done.size()<=10000);
            *out++=U(K);
            *out++=U(K>>64);
            *out++=a;
            *out++=cost;
            for (int v : w) *out++=v;
        }
    };

    for (int k=0; k<8; ++k) {
        if (find(g,g+k,g[k])<g+k) continue;
        if (r[k]==2) {
            // A rank-four partner of weight zero or sixteen.
            test(g[k],16);
            for (L v : vols) if (wt(v^g[k])==24) test(v^g[k],24);
            continue;
        }
        assert(r[k]==3);
        int row[8]={};
        for (int x=p[k]; x; x&=x-1) {
            int a=list2[__builtin_ctz(x)], b=a&-a;
            row[__builtin_ctz(b)]^=a^b;
            row[__builtin_ctz(a^b)]^=b;
        }
        // Take a basis of the rank-six polar image.
        int z[8], pivot[8]={}, c=0;
        for (int t : row) while (t) {
            int j=__builtin_ctz(t);
            if (!pivot[j]) {
                z[c++]=pivot[j]=t;
                break;
            }
            t^=pivot[j];
        }
        assert(c==6);

        // Traverse the nonzero elements of its fourth exterior power.
        L b[15];
        int n=0;
        for (int s=0; s<64; ++s) if (__builtin_popcount(s)==4) {
            int w[4], u=0;
            for (int j=0; j<6; ++j) if (s>>j&1) w[u++]=z[j];
            b[n++]=volume4(w[0],w[1],w[2],w[3]);
        }
        assert(n==15);
        L K=0;
        for (int x=1; x<32768; ++x) {
            K^=b[__builtin_ctz(x)];
            int a=wt(K);
            if ((a==16 || a==24) && wt(K^g[k])<=24) test(K,a);
        }
    }
    return int(done.size());
}
