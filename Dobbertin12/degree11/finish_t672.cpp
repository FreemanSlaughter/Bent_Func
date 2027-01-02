#include "finish656.cpp"
#include "extra_t672.cpp"
// Vectorized checks on one mask. Return 0 for a direct exclusion, -1 for
// a derivative exclusion, and the number of live budgets otherwise.
extern "C" int refine(int *p,int *mus,int n,int *b,int *e,int len,int inc,int *qfloor,int *Y,int *cut){
    int sums[240]={},ma[240]={}; assert(len<240);
    vector<int> ord[9];
    for(int i=0;i<n;i++){
        int r[8],mu=mus[i],g=0;
        for(int j=0;j<8;j++){
            r[j]=half(p[8*i+j]);
            g+=r[j]==3;
        }
        if(mu)ord[g].push_back(i);
        int m=0,s=0,code=0;
        for(int j=0;j<8;j++){
            int z=1;for(int k=0;k<r[j];k++)z*=9;
            code+=z;
            m+=r[j]==3?32:r[j]==2?16:0;
        }
        int zc=0;
        if(mu){
            zc=1024;
            for(int mask=1;mask<256;mask++){
                int dep=0,ind=m;
                for(int j=mask;j;j&=j-1){
                    int t=r[__builtin_ctz(j)];
                    dep+=t==3?44:32;
                    ind-=t==3?32:t==2?16:0;
                }
                zc=min(zc,max(dep,mu)+ind);
            }
        }
        int l=0,f=0;
        if(g==8){
            int v=partners(p+8*i),a=v/10,k=v%10;
            l=256-8*k;
            f=224-12*a;
            if(mu){
                l=max(l,24*k+mu);
                int best=224;
                for(int j=0;j<=a;j++)for(int t=0;t<=8-a;t++)
                   best=min(best,16*(a-j)+28*(8-a-t)+max(32*j+40*t,mu));
                f=max(f,best);
                // Correct l by minimizing over all counts up to k.
                for(int j=0;j<k;j++)l=min(l,24*j+max(32*(8-j),mu));
            }
        }
        for(int t=0;t<len;t++){
            int y=qfloor[code*768+e[t]];
            if(g==8)y=max(y,e[t]>=3*l?16:e[t]>=3*f?24:e[t]>=576?28:32);
            if(mu&&e[t]<3*zc)y=max(y,16);
            sums[t]+=y;ma[t]=max(ma[t],y);
            Y[t*n+i]=y;
        }
    }
    int maxe=0;
    for(int i=0;i<len;i++)if(sums[i]<=b[i]*inc&&ma[i]<=b[i])maxe=max(maxe,e[i]);
    if(!maxe)return 0;
    int bound=0;
    for(int k=8;k>=0;k--)for(int j:ord[k]){
        int w[4];quick(p+8*j,mus[j],w);
        bound=max(bound,*min_element(w,w+4));
        if(bound>maxe)return -1;
    }
    int t=0;
    for(int i=0;i<len;i++)if(sums[i]<=b[i]*inc&&ma[i]<=b[i]&&e[i]>=bound)cut[t++]=i;
    return t;
}

// At e<552, if no word is zero there must be at least two words of
// weight 16. This is a shorter all-volumes test than small_cap.
extern "C" int two_vol(int *p,int cap){
    assert(cap<552);
    L g[8];int h[8];
    for(int i=0;i<8;i++)g[i]=divsq(p[i]),h[i]=half(p[i]);
    auto passes=[&](L K){
        int total=0;
        for(int j=0;j<8;j++){
            total+=costw[h[j]][wt(K^g[j])];
            if(total>cap)return false;
        }
        return true;
    };
    for(L v:g)if(passes(v))return 0;
    for(int i=0;i<7;i++){
        vector<L> diff;bool repeat=false;
        for(int j=0;j<i;j++)if(g[j]==g[i])repeat=true;
        if(repeat)continue;
        for(int j=i+1;j<8;j++)if((rankscore(g[j]^g[i])&31)<=12)
            diff.push_back(g[j]^g[i]);
        if(diff.empty())continue;
        for(L v:vols)for(L d:diff)if(!d||findvol(v^d)>=0){
            if(passes(v^g[i]))return 0;
            break;
        }
    }
    return 1;
}
