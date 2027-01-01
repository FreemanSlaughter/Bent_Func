#include "finish656.cpp"
extern "C" int minfloor(int *p,int cap){
 L g[8];for(int j=0;j<8;j++)g[j]=divsq(p[j]);
 int best=999;
 for(int k=0;k<8;k++)if(half(p[k])==3)
 for(int t=-1;t<(int)vols.size();t++){
    auto h=t<0?g[k]:vols[t]^g[k];
    if(wt(h)>cap)continue;
    int s=0;
    for(int j=0;j<8;j++)s+=costw[half(p[j])][wt(h^g[j])];
    best=min(best,s);
 }
 return best;
}
