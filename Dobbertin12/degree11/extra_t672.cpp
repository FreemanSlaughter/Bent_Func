// Small-partner count of check_last624e.py, repeated on rank-six cuts.
#include <cassert>
extern "C" int partners(const int *p){
 int r[8][8]={},D[8][2]={},a=1;
 for(int i=0;i<8;i++){
   for(int j=0,z=0;j<8;j++)for(int k=0;k<j;k++,z++)if(p[i]>>z&1)r[i][j]|=1<<k,r[i][k]|=1<<j;
   int b[8]={},x[8]={},n=0;
   for(int j=0;j<8;j++){
      int h=r[i][j],m=1<<j;
      while(h){
        int t=__builtin_ctz(h);
        if(!b[t]){b[t]=h;x[t]=m;break;}
        h^=b[t];m^=x[t];
      }
      if(!h){assert(n<2);D[i][n++]=m;}
   }
   assert(n==2);
   int c=1;for(int j=0;j<i;j++)c+=D[j][0]==D[i][0]&&D[j][1]==D[i][1];
   if(c>a)a=c;
 }
 int best=5;for(int mask=255;mask>=1;mask--){
    int m=__builtin_popcount(mask);if(m<6)continue;
    int b[8]={},B[8]={},l=0;
    for(int i=0;i<8&&l<5;i++)if(mask>>i&1)for(int y:D[i]){
      while(y){
        int j=__builtin_ctz(y);
        if(!b[j]){b[j]=y;B[l++]=y;break;}
        y^=b[j];
      }
    }
    if(l>4)continue;
    bool good=true;
    if(l==4)for(int i=0;i<8&&good;i++)if(mask>>i&1){
      bool nonzero=false;
      for(int j=0;j<l;j++){
         int q=0;for(int z=B[j];z;z&=z-1)q^=r[i][__builtin_ctz(z)];
         for(int k=0;k<j;k++)nonzero|=__builtin_parity(q&B[k]);
      }
      if(!nonzero)good=false;
    }
    if(good&&m>best)best=m;
 }
 return 10*a+best;
}
