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

// Stationary tests on b17. See boundary17_672.md.
extern "C" int smin(int *p,int h){
 L g[8];for(int j=0;j<8;j++)g[j]=divsq(p[j]);
 int best=1000;
 for(int k=0;k<vols.size();k++){
  bool z=1;for(int j:volrows[k]) if(__builtin_parity(h&j))z=0;
  if(!z)continue;
  int a[8],b[8],sm=0;
  for(int i=0;i<8;i++){
     int w=wt(vols[k]^g[i]);
     a[i]=w;b[i]=w<=24?32:max(w,40);sm+=w;
  }
  if(3*sm>=best)continue;
  for(int v=1;v<256;v++){
    int x=0,y=0;
    for(int j=0;j<8;j++)if(v>>j&1)x+=b[j];else y+=a[j];
    best=min(best,3*(max(128,x)+y));
  }
 }
 return best;
}
extern "C" int min24(int *p,int h){
 L g[8];for(int j=0;j<8;j++)g[j]=divsq(p[j]);
 int best=1000;
 for(int k=0;k<vols.size();k++){
  bool z=1;for(int j:volrows[k]) if(__builtin_parity(h&j))z=0;
  if(!z)continue;
  for(int t=0;t<8;t++){
   L K=vols[k]^g[t];
   if(wt(K)!=24)continue;
   int a[8],b[8],sm=0;
   for(int i=0;i<8;i++){
     int w=wt(K^g[i]);
     a[i]=w;b[i]=w<=24?32:max(w,40);sm+=w;
   }
   if(3*sm>=best)continue;
   for(int v=1;v<256;v++){
    int x=0,y=0;
    for(int j=0;j<8;j++)if(v>>j&1)x+=b[j];else y+=a[j];
    best=min(best,3*(max(128,x)+y));
   }
  }
 }
 return best;
}
