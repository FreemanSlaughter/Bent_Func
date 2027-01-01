#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int A[64],Q[64],L[16],W[128],G[64],g;
int chi(int i,int j){return dot(i,j)^(j>>6);}
int form(int x,int p){int z=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++,k++)z^=(x>>i)&(x>>j)&(p>>k);return z&1;}
void mobius(Vec &x,int direction){
 for(int step=1;step<1024;step*=2)
   for(int i=0;i<1024;i++)if(i&step)x[i]+=direction*x[i^step];
}
bool cubic(Vec word){
 mobius(word,-1);
 for(int i=0;i<1024;i++)if(__builtin_popcount(i)>3&&word[i]%2)return false;
 return true;
}
int v,n,off,mincost,ex,tested;
int sizes[6];
// Recover pi from its preferred values. Then make spectral and fifth-degree tests.
void lift(int f,int h){
 Vec d{},X{},Z{},K{},prefer{},err{},M{};
 for(int i=0;i<1024;i++){
   int e=i>>6,y=i&63,l=L[e],s=dot(v,y),t=(e==15);
   M[i]=l^off^s;
   int q=M[i]^Q[y];
   K[i]=G[y]^chi(y,f);
   d[i]=(e==ex)^(M[i]&(dot(h,e)^(h>>4)));
   int b=K[i]^M[i]^d[i]^(l&Q[y]);
   X[i]=2*q+4*(1-2*q)*b;
   int k=__builtin_popcount(y);
   Z[i]=(1-2*(s^off))*(k+k%2-3-2*(l-2*t));
   prefer[i]=(1-q)*M[i]*b*(1-d[i]);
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
 for(int e=0;e<16;e++){
   if(e==ex)continue;
   int free[8]={},size=0,offset=e*64;
   for(int y=0;y<64;y++)if(!Q[y]&&K[offset+y])free[size++]=y;
   int found=0;
   for(int m=0;m<(1<<size);m++){
     int w[64];
     for(int y=0;y<64;y++)w[y]=err[offset+y]^prefer[offset+y];
     for(int j=0;j<size;j++)w[free[j]]^=(m>>j)&1;
     for(int k=1;k<64;k*=2)for(int y=0;y<64;y++)if(y&k)w[y]^=w[y^k];
     bool valid=true;
     for(int y=0;y<64;y++)if(__builtin_popcount(y)>3&&w[y])valid=false;
     if(!valid)continue;
     for(int j=0;j<size;j++)prefer[offset+free[j]]^=(m>>j)&1;
     found=1;
     break;
   }
   assert(found);
 }
 for(int y=0;y<64;y++){
    int t=0;for(int e=0;e<16;e++)if(e!=ex)t^=err[e*64+y]^prefer[e*64+y];
    int i=ex*64+y;
    assert(!(t^err[i]^prefer[i])||!M[i]||(!Q[y]&&K[i]));
    prefer[i]=t^err[i];
 }
 Vec vs{},us{};
 int mag=0,special=0;
 for(int i=0;i<1024;i++){
   err[i]^=prefer[i];
   int x0=((X[i]+8*prefer[i]+24)%16)-8;
   int x1=((X[i]+8*prefer[i]+4*M[i]+8*d[i]+24)%16)-8;
   mag=max({mag,abs(x0),abs(x1)});special+=(abs(x0)==8)+(abs(x1)==8);
   vs[i]=x0+x1;us[i]=x0-x1;
 }
 assert(cubic(err)&&mag<=8&&special<=5);
 // Each centered residue of magnitude eight allows a choice of sign.
 int np=0;
 for(int x=0;x<1<<special;x++){
   int val[2048],r=0;
   Vec V=vs,U=us;
   for(int i=0;i<1024;i++)for(int b=0;b<2;b++){
      int Xs=(vs[i]+(1-2*b)*us[i])/2;
      int e=i>>6,y=i&63,l=L[e],s=dot(v,y),de=e==15;
      if(Xs==-8&&(x>>r++&1)){Xs=8;V[i]+=16;U[i]+=16*(1-2*b);}
      int Zs=Z[i]+b*(1-2*(s^off))*4*(l-2*de);
      val[i+1024*b]=Xs+Zs;
   }
   fw(V.data());fw(U.data());int s=0;
   for(int i=0;i<1024;i++)if(V[i]%1024||U[i]%1024){s=999999;break;}else s+=abs(V[i])+abs(U[i]);
   if(s>=999999)continue;
   np++;
   for(int t=1;t<2048;t*=2)for(int i=0;i<2048;i++)if(i&t)val[i]-=val[i^t];
   for(int i=0;i<2048;i++)if(__builtin_popcount(i)>=5)assert(val[i]%32==0);
   assert(s==18432);
   sizes[special]++;
 }
 assert(np==1);

}
void go(int f){
 for(int ev=0;ev<16;ev++){
  ex=ev;
  Vec U{};
  int I=0,j=0;
  for(int e=0;e<16;e++)for(int y=0;y<64;y++)if(dot(v,y)==(L[e]^off)){
    int k=G[y]^chi(y,f);
    if(e==ex&&!Q[y]){I++;j+=k;}
    if(Q[y])U[e*64+y]=1-2*(k^L[e]^(e==ex));
  }
  int price=32*(560+192+I-8*j)+64*((n-64)/2)-4*fw(U.data());
  mincost=min(price,mincost);
  if(n==496){assert(price>26496);continue;}
  int h=-1;
  for(int i=0;i<16;i++){
    int a[16];
    for(int e=0;e<16;e++)a[e]=(e==15)^(e==ex)^(L[e]*dot(e,i));
    for(int j=1;j<16;j*=2)for(int e=0;e<16;e++)if(e&j)a[e]^=a[e^j];
    if(!(a[7]|a[11]|a[13]|a[14]|a[15])){assert(h<0);h=i;}
  }
  assert(h>=0);
  for(int b:{0,16}){tested++;lift(f,h^b);}
 }
}
int main(){
 for(int y=0;y<64;y++){
  int k=__builtin_popcount(y);A[y]=k==0||k>=5;Q[y]=((k+1)/2)%2;
  if(y<16)L[y]=k==0||k>=3;
 }
 vector<int> gs,fs;
 for(g=0;g<32768;g++){
   for(int y=0;y<64;y++)G[y]=A[y]^form(y,g);
   for(int i=0;i<128;i++){W[i]=0;for(int y=0;y<64;y++)if(!Q[y])W[i]+=G[y]^chi(y,i);}
   if(*min_element(W,W+128)!=5)continue;
   gs.push_back(g);fs.push_back(find(W,W+128,5)-W);
 }
 assert(gs.size()==112);
 for(int u:{1,3,7})for(int c:{496,528}){
  v=u;n=c;int nn=0;
  for(int e=0;e<16;e++)for(int y=0;y<64;y++)nn+=Q[y]^dot(v,y)^L[e];
  assert(nn==496||nn==528);off=(nn!=n);mincost=1<<29;
  for(int i=0;i<112;i++){
    g=gs[i];
    for(int y=0;y<64;y++)G[y]=A[y]^form(y,g);
    go(fs[i]);
  }
  if(n==528)assert(mincost>=29376);
  cout<<v<<" "<<n<<" "<<mincost<<endl;
 }
 assert(tested==10752);
 cout<<"Lifts "<<tested<<", counts by number of sign choices:";
 for(int i:sizes)cout<<" "<<i;
 cout<<endl;
}
