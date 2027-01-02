// See coupled_b24_672.md. The free coordinate of each section has mask 128.
#include "finish656.cpp"

extern "C" int moving16(const int *p){
    L G[8];
    for(int i=0;i<8;i++) {
        assert((p[i]>>21)==0);
        G[i]=divsq(p[i]);
    }
    int best=10000, count=0;
    for(size_t t=0;t<vols.size();t++){
        const auto &A=volrows[t];
        if(find(A.begin(),A.end(),128)==A.end())continue;
        // Normal form for a moving volume after shearing the free bit.
        count++;
        for(int i=0;i<8;i++){
            L K=G[i]^vols[t];
            int c=0;
            for(int j=0;j<8;j++){
                c+=wt(K^G[j]);
                if(c>=best)break;
            }
            best=min(best,c);
        }
    }
    assert(count==11811);
    return 3*best;
}
