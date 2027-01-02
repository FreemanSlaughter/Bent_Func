// Punctured moments on the complement of a codimension-two flat.
#include "moment688.cpp"
namespace moments688 {
static int idx[2048];
static vector<int> polys;
Row add(Row a,const Row& b){
 for(int i=0;i<4;i++)a[i]^=b[i];
 return a;
}
Row key(int u){
 Row v={};
 if(__builtin_popcount(u)>=2)v[idx[u]/64]=U(1)<<(idx[u]%64);
 return v;
}
int off_flat(const Data& h,int a,int b){
 // An affine form uses a high bit 2048 for a constant.
 Row F[134],G[134]={},P[134],D[24]={},J[495]={};
 int n=0;
 for(int m:polys)for(int v:{a,b}){
    Row r={},p={};
    for(int w=v;w;w&=w-1){
        int x=m|((w&-w)&2047);
        if(__builtin_popcount(x)>=2){
            p=add(p,key(x));
            r=add(r,h.M[idx[x]]);
        }
        if(n<24&&x){
            int k=x&(x-1)?11+idx[x]:__builtin_ctz(x);
            D[n][k/64]^=U(1)<<(k%64);
        }
    }
    P[n]=p;F[n++]=r;
 }
 assert(n==134);
 for(int i=0;i<134;i++)for(int j=0;j<134;j++){
    U u=0;
    for(int z=0;z<4;z++)u^=F[i][z]&P[j][z];
    G[i][j/64]|=U(__builtin_parityll(u))<<(j%64);
 }
 int r=rank<4>(F,134),s=rank<3>(G,134),t=rank<4>(F,24);
 for(int i=0;i<495;i++){
    Row v;
    if(i<330)v=h.H[i];
    else{
        U w=h.M[i-330+55][0]&((U(1)<<55)-1);
        v={w<<11,w>>53,0,0};
    }
    for(int j=0;j<24;j++)J[i][0]|=U(__builtin_parityll((v[0]&D[j][0])^(v[1]&D[j][1])))<<j;
 }
 return 2*(r+rank<1>(J,495)-t)-s;
}
extern "C" int punctured(uint64_t g){
 if(polys.empty()){int count=0;
    for(int i=0;i<=3;i++)for(int m:masks[i]){
        if(i<3)polys.push_back(m);
        if(i>=2)idx[m]=count++;
    }
 }
 Data h=tables[0][g&255];
 for(int j=1;j<7;j++)combine(h,tables[j][(g>>(8*j))&255]);
 assert(!(g>>54));
 int a=(g>>36)&511,b=(g>>45)&511;
 assert(a&&b&&a!=b);
 int floor=256;
 for(int u:{0,2048})for(int v:{0,2048})
    floor=min(floor,128+off_flat(h,a^u,b^v));
 return floor;
}
}
