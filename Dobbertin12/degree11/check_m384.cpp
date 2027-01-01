#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int A[64],Q[64],L[16],W[128],G[64],g,F[16],mu;
int chi(int i,int j){return dot(i,j)^(j>>6);}
int form(int x,int p){int z=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++,k++)z^=(x>>i)&(x>>j)&(p>>k);return z&1;}
int mn[8][3],cnt[8][3],sur[8][3];
void test(int kind,int w){
 auto i=mu;
 cnt[i][kind]++;
 Vec U{};
 for(int e=0;e<16;e++)if(!L[e])for(int y=0;y<64;y++)if(Q[y]){
  U[e*64+y]=1-2*(G[y]^chi(y,F[e]));
 }
 auto u=U;
 int d=64*280-4*fw(u.data());
 d+=224*w;
 mn[i][kind]=min(mn[i][kind],d);
 if(d<=28544){
   sur[i][kind]++;
   if(kind)assert(i==1&&d>=27872&&kind==1);
   else if(i==5)assert(w==80&&d>=26656);
   else assert(i==1&&((w==16&&d==10880)||(w==84&&d>=25216)));
 }
}
void rec(int kind,int j,int w){
 if(w>120)return;
 if(j==16){
   int b=0;for(int x:F)b^=x>>6;
   if(!b)test(kind,w);
   return;
 }
 rec(kind,j+1,w);F[j]^=64;
 rec(kind,j+1,w-36+2*W[F[j]]);F[j]^=64;
}
// Integer coefficient transform and binary evaluation.
void mobius(Vec &x,int direction){
 for(int step=1;step<1024;step*=2)
   for(int i=0;i<1024;i++)if(i&step)x[i]+=direction*x[i^step];
}
bool cubic(Vec word){
 mobius(word,-1);
 for(int i=0;i<1024;i++)if(__builtin_popcount(i)>3&&word[i]%2)return false;
 return true;
}
void lift(int choice,int exception=0){
 Vec d{},r{},X{},Z{},K{},J{},prefer{},err{};
 for(int i=0;i<1024;i++){
   int e=i>>6,y=i&63,l=L[e],a=0,del=e==15;
   r[i]=Q[y]^a;
   int q=l^r[i];
   K[i]=G[y]^chi(y,F[e]);
   int extra=exception==1?((e&1)*__builtin_parity(e)):exception==3?int((e&3)==3):0;
   d[i]=del^(l&(1^choice))^extra;
   J[i]=A[y]^(l&Q[y])^del;
   int b=K[i]^l^d[i]^(l&r[i]);
   X[i]=2*q+4*(1-2*q)*b;
   int k=__builtin_popcount(y);
   Z[i]=(1-2*a)*(k+k%2-3-2*(l-2*del));
   prefer[i]=(1-q)*l*b*K[i];
   err[i]=X[i]+Z[i];
 }
 mobius(err,-1);
 for(int i=0;i<1024;i++){
   if(__builtin_popcount(i)<=3)err[i]=0;
   assert(err[i]%8==0);
   err[i]=(err[i]/8)&1;
 }
 mobius(err,1);
 for(int i=0;i<1024;i++)err[i]&=1;
 // Recover the unknown free entries in pi by requiring cubicity per label.
 for(int e=0;e<16;e++){
   if(exception&&exception==e)continue;
   int free[8]={},size=0,offset=e*64;
   for(int y=0;y<64;y++)if(!r[offset+y]&&K[offset+y]){
      assert(size<7);free[size++]=y;
   }
   int found=0;
   for(int m=0;m<(1<<size);m++){
     int w[64];
     for(int y=0;y<64;y++)w[y]=err[offset+y]^prefer[offset+y];
     for(int j=0;j<size;j++)w[free[j]]^=(m>>j)&1;
     for(int k=1;k<64;k*=2)for(int y=0;y<64;y++)if(y&k)w[y]^=w[y^k];
     bool valid=true;
     for(int y=0;y<64;y++)if(w[y]&&__builtin_popcount(y)>3)valid=false;
     if(!valid)continue;
     for(int j=0;j<size;j++)prefer[offset+free[j]]^=(m>>j)&1;
     found=1;
     break;
   }
   assert(found);
 }
 Vec vs{},us{};
 for(int i=0;i<1024;i++){
   err[i]^=prefer[i];
   int x0=((X[i]+8*prefer[i]+24)%16)-8;
   int x1=((X[i]+8*prefer[i]+4*L[i>>6]+8*d[i]+24)%16)-8;
   if(exception){
      int y=i&63,e=i>>6;
      int R=(L[e]-2*(e==15))*(1-2*(L[e]^d[i]^(e==15)));
      if(e==exception)R=exception==1?-2:2;
      if(e==exception)R*=1-2*choice;
      int u=__builtin_popcount(y),v=4-u-u%2;
      if(e!=exception)assert(x0==v+2*R&&x1==v-2*R);
      else{
        x0=v+2*R;x1=v-2*R;
        assert((x0-X[i])%8==0&&(x1-x0-8*d[i])%16==0);
        err[i]^=prefer[i]^(((x0-X[i])/8)&1);
      }
   }
   assert(abs(x0)<=8&&abs(x1)<=8);
   vs[i]=x0+x1;us[i]=x0-x1;
 }
 assert(cubic(err));
 fw(vs.data());fw(us.data());
 int sumv=0,sumu=0;
 for(int i=0;i<1024;i++){
   assert(vs[i]%1024==0&&us[i]%1024==0);
   sumv+=abs(vs[i]);sumu+=abs(us[i]);
 }
 assert(sumv+sumu==16384);
}
int main(){
 memset(mn,0x3f,sizeof mn);
 for(int y=0;y<64;y++){
   int k=__builtin_popcount(y);
   A[y]=k==0||k>=5;Q[y]=((k+1)/2)%2;
   if(y<16)L[y]=k==0||k>=3;
 }
 for(g=0;g<32768;g++){
   for(int y=0;y<64;y++)G[y]=A[y]^form(y,g);
   for(int i=0;i<128;i++){W[i]=0;for(int y=0;y<64;y++)if(!Q[y])W[i]+=G[y]^chi(y,i);}
   mu=*min_element(W,W+128);if(mu>7)continue;
   assert(count(W,W+128,mu)==1);
   int b=find(W,W+128,mu)-W;
   if(mu==1)assert(!g||g==32767);
   fill(F,F+16,b);
   if(mu==5)for(int s:{0,1})lift(s);
   if(!g)for(int s:{0,1})for(int e:{1,3})lift(s,e);
   {fill(F,F+16,b);rec(0,0,16*mu);}
   for(int i=0;i<64;i++)if(i!=(b&63)){
    int c=i+64*(W[i]>18);
    assert(W[c]-mu>=(mu==1?14:mu==5?6:2));
    int w=10*mu+6*W[c];
    if(w>120)continue;
    for(int t=0;t<16;t++){
      for(int e=0;e<16;e++)F[e]=L[e^t]?c:b;
      rec(t?1:2,0,w);
    }
   }
 }
 for(int i:{1,5,7})for(int j=0;j<3;j++)if(cnt[i][j])cout<<"mu "<<i<<" kind "<<j<<" cnt "<<cnt[i][j]<<" remaining "<<sur[i][j]<<" min "<<mn[i][j]<<endl;
 assert(sur[1][0]==242&&sur[1][1]==840&&sur[5][0]==112);
 // Penalty for the unaltered sign and for a single label complement.
 for(int f=0;f<=10;f++){
    Vec U{};
    int j=0;
    for(int e=0;e<16;e++)if(!L[e]){
      j++;
      for(int y=0;y<64;y++)U[e*64+y]=Q[y]*(1-2*(A[y]^(f==j)));
    }
    int pen=64*280-4*fw(U.data());
    assert(pen==(f?7168:7296));
 }
}
