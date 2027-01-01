// A rank-seven pair on cut 15. See edge_b24_672.md.
#include "finish656.cpp"

// For a fourth part with first multiplication rank seven, find its unique factor.
static int factor7(L v){
    assert((rankscore(v)>>5)==7);
    U rows[8]={};
    for(int k=0;k<70;k++) if((v>>k)&1){
        int m=list4[k];                     // complement of this monomial
        for(int i=0;i<8;i++) if((m>>i)&1)
            rows[i]^=U(1)<<num[m^(1<<i)];
    }
    for(int t=1;t<256;t++){
        U value=0;
        for(int i=0;i<8;i++) if((t>>i)&1)value^=rows[i];
        if(!value)return t;
    }
    abort();
}

// We use h=128. The 35 monomials containing the final coordinate
// have complements below 128, index 0 through 34.
static bool moving(L v){
    return v&((L(1)<<35)-1);
}

extern "C" void edge672(int *p,int *out){
    constexpr int cap=644;
    L g[8];
    for(int i=0;i<8;i++){
        assert(p[i]>=0&&p[i]<(1<<21)&&half(p[i])==3);
        g[i]=divsq(p[i]);
        assert(!moving(g[i]));
        for(int j=0;j<i;j++)assert(g[i]!=g[j]);
    }
    int needed=0;
    out[0]=stationary(p,128,128,cap,&needed);
    assert(out[0]>cap&&needed>0);
    int rank1[8][8]={};
    out[1]=999;
    for(int i=0;i<8;i++){
        int cost=3*16;
        for(int j=0;j<8;j++)if(j!=i){
            int r=rankscore(g[i]^g[j]);
            rank1[i][j]=r>>5;
            // One 16, all other weights at least 24. See finish656.md.
            int d=((r>>5)<=6&&(r&31)<=14)?24:(r&31)<=12?28:32;
            cost+=3*d;
        }
        out[1]=min(out[1],cost);
    }
    assert(out[1]>cap);
    out[2]=999;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
        L D=g[i]^g[j];
        if(findvol(D)<0)continue;
        for(L v:vols)if(moving(v)&&findvol(v^D)>=0){
            int cost=0;
            for(int k=0;k<8;k++)cost+=3*wt(v^g[i]^g[k]);
            out[2]=min(out[2],cost);
        }
    }
    assert(out[2]>cap);

    // No weight below 24. At least three labels at weight 24.
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++)
        assert(max({rank1[i][j],rank1[i][k],rank1[j][k]})>=7);
    out[3]=999;
    for(int i=0;i<8;i++){
        map<int,vector<int>> group;
        for(int j=i+1;j<8;j++)if(rank1[i][j]==7)
            group[factor7(g[i]^g[j])].push_back(j);
        for(const auto &[a,js]:group){
            assert(0<a&&a<128);
            for(int b=1;b<128;b++)if((a^b)>b){
                planeforms(a,b,[&](L v){
                    if(!moving(v))return;
                    L K=g[i]^v;
                    bool good=false;
                    for(int j:js)if(rankscore(K^g[j])==32*6+10){good=true;break;}
                    if(!good||rankscore(v)!=32*6+10)return;
                    int cost=0;
                    for(int k=0;k<8;k++)cost+=3*max(24,wt(K^g[k]));
                    out[3]=min(out[3],cost);
                });
            }
        }
    }
    assert(out[3]>cap);
}
