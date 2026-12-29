// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Search reduced triples of independent input forms using the supplied moments.
#include <cstdio>
#include <cstdint>
using U = uint16_t;
constexpr int N = 1 << 14;
U moment[14][14][14][6], pair_rows[14][14][6];
int main() {
    int i,j,k,seen=0;
    while (scanf("%d%d%d",&i,&j,&k)==3) {
        if (i<0 || i>=j || j>=k || k>=14) return 1;
        for (int f=0; f<6; ++f) {
            int v;
            if(scanf("%d",&v)!=1 || v<0 || v>=N) return 1;
            moment[i][j][k][f]=moment[i][k][j][f]=moment[j][i][k][f]=
            moment[j][k][i][f]=moment[k][i][j][f]=moment[k][j][i][f]=v;
        }
        ++seen;
    }
    if (seen!=364) return 1;
    long long count=0, triples=0;
    for (int a=1; a<N; ++a) {
        int l=a&-a;
        if(l>=N/4) continue;
        // Contract the four-form with a. The final coordinate is bit-packed.
        for(int s=0; s<14; ++s) for(int t=0; t<14; ++t) for(int f=0; f<6; ++f) {
            int v=0;
            for(int m=a; m; m&=m-1) v^=moment[__builtin_ctz(m)][s][t][f];
            pair_rows[s][t][f]=v;
        }
        for(int b=2*l; b<N; b+=2*l) {
            int t=b&-b;
            if(t>=N/2 || (a&t)) continue;
            ++count;
            // The second contraction has a,b in its kernel. Rank 12 is decisive.
            U piv[14]={};
            int dim=0;
            for(int f=0; f<6 && dim<12; ++f) for(int s=0; s<14 && dim<12; ++s) {
                int w=0;
                for(int m=b; m; m&=m-1) w^=pair_rows[__builtin_ctz(m)][s][f];
                while(w) {
                    int bit=__builtin_ctz(w);
                    if(!piv[bit]) {piv[bit]=w; ++dim; break;}
                    w^=piv[bit];
                }
            }
            if(dim==12) continue;
            for(int c=2*t; c<N; c+=2*t) {
                if((c&-c)&(a|b)) continue;
                bool ok=true;
                for(U w:piv) if(__builtin_parity(w&c)) {ok=false;break;}
                if(ok) ++triples;
            }
        }
    }
    printf("Reduced pairs: %lld, surviving triples: %lld\n",count,triples);
    return count!=44722860 || triples!=0;
}
