#include <bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int A[64],Q[64],G[64],L[16],al[16],W[2][128],lo[2],n,C,g,s[16],f[16],labels[16];
int parity(int x,int f){return dot(x,f)^(f>>6);}
int form(int x,int p){int z=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++,k++)z^=(x>>i)&(x>>j)&(p>>k);return z&1;}
void transform(int* h){
 for(int s=1;s<64;s*=2)for(int j=0;j<64;j+=2*s)for(int k=j;k<j+s;k++){
   int a=h[k],b=h[k+s];h[k]=a+b;h[k+s]=a-b;
 }
}
void gamma(){
 int f[2][64]={};
 for(int y=0;y<64;y++)f[Q[y]][y]=1-2*G[y];
 for(int a=0;a<2;a++){
   transform(f[a]);
   for(int x=0;x<128;x++)W[a][x]=(36-8*a-((x&64)?-1:1)*f[a][x&63])/2;
   lo[a]=*min_element(W[a],W[a]+128);
 }
}
int low(int a,int h){return min(W[a][h],W[a][h+64]);}
int best(int a){int h=0;while(low(a,h)!=lo[a])h++;return h;}
long long cnt[9]={};
int mn[9],aff;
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
void lift(int delta,int choice){
 Vec d{},r{},X{},Z{},K{},J{},prefer{},err{};
 for(int i=0;i<1024;i++){
   int e=i>>6,y=i&63,l=L[e],a=al[e],del=e==delta;
   r[i]=Q[y]^a;
   int q=l^r[i];
   K[i]=G[y]^parity(y,f[e]);
   d[i]=del^(l&(a^1^choice));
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
   assert(abs(x0)<=6&&abs(x1)<=6);
   vs[i]=x0+x1;us[i]=x0-x1;
 }
 assert(cubic(err));
 fw(vs.data());fw(us.data());
 int sumv=0,sumu=0;
 for(int i=0;i<1024;i++){
   assert(vs[i]%1024==0&&us[i]%1024==0);
   sumv+=abs(vs[i]);sumu+=abs(us[i]);
 }
 assert(sumv==10240&&sumu==6144);
 cnt[5]++;
}
void flat_check(){
 int x[2]={0,55};
 for(int u:x){
  int P[8];
  for(int j=0;j<8;j++){
    P[j]=u^((j&1)?u^63:0)^((j&2)?u^31:0)^((j&4)?u^47:0);
  }
  for(int t=0;t<64;t++){
    int q=0,w=0;
    for(int z:P){
      q+=Q[z^t];
      w+=(1-Q[z^t])*(G[z^t]^parity(z^t,best(0)+(W[0][best(0)]!=lo[0]?64:0)));
    }
    assert(q>=2&&q<=6&&w<5);
  }
 }
}
void compare(int price){
 int p=0;
 Vec V{};
 for(int i=0;i<16;i++)if(!L[i])for(int y=0;y<64;y++)if(Q[y]!=al[i]){
   V[i*64+y]=1-2*(G[y]^parity(y,f[i]));p++;
 }
 Vec tmp=V;
 int d=64*p-4*fw(tmp.data());
 int t=C-price;
 if(aff>=0){
   cnt[0]++;mn[0]=min(mn[0],price+d);
   assert(d>t);
   return;
 }
 cnt[2]++;mn[2]=min(mn[2],price+d);
 if(d>t)return;
 cnt[3]++;
 int paritysum=0;for(int i=0;i<16;i++)paritysum^=f[i]>>6;
 if(paritysum)return;
 cnt[4]++;
 assert(price==14336&&n==528);
 for(int i=0;i<16;i++)assert(f[i]==f[i%2]);
 for(int delta=0;delta<16;delta++)if(L[delta])
    for(int c=0;c<2;c++)lift(delta,c);
}
void rec(int j,int m,int price){
 if(j==m){compare(price);return;}
 int i=labels[j],a=al[i],r=s[i];
 for(int h=r;h<128;h+=64){
   int p=price+(i==aff?32:224)*(W[a][h]-low(a,r));
   if(p>C)continue;
   f[i]=h;rec(j+1,m,p);
 }
}
void put(){
 int price=aff>=0?192*56:0;
 for(int i=0;i<16;i++)price+=(i==aff?32:224)*(aff>=0&&L[i]?lo[al[i]]:low(al[i],s[i]));
 if(price>C)return;
 cnt[1]++;
 rec(0,aff>=0?10:16,price);
}
void exceptional(){
 if(n==496||lo[0]>=7)return;
 for(aff=0;aff<16;aff++)if(!L[aff]){
  if(lo[0]==5){for(int i=0;i<16;i++)s[i]=best(al[i]);put();continue;}
  int b=best(0);
  for(int ex:{1,3,5,9}){
   if(!al[aff]&&ex!=aff)continue;
   for(int r=0;r<64;r++){
    for(int i=1;i<16;i+=2)if(!L[i])s[i]=b^((i==ex)?r:0);
    for(int z=0;z<64;z++){
     for(int i=0;i<16;i+=2){
       int a=z;
       for(int k=2;k<=8;k*=2)if(i&k)a^=s[k+1]^s[1];
       s[i]=a;
     }
     put();
    }
   }
  }
 }
}
int discrepancy(int i,int b){
 return (b&1)^dot(i,b&14)^((b>>4)&L[i]);
}
void normal(){
 aff=-1;
 if(lo[0]==5){
  int u[2]={best(0),best(1)};
  for(int c=0;c<64;c++)for(int r=c?1:0;r<(c?64:1);r++){
    for(int i=0;i<16;i++)s[i]=u[al[i]]^((dot(i,c)^((c>>5)&L[i])^((c>>4)&1))?r:0);
    put();
  }
 }else{
  int a=lo[0]==9;
  int u=best(a),h=al[0]^a;
  for(int S=0;S<256;S++)if(__builtin_popcount(S)<=4){
   int b=0,c=0;
   for(int d=1;d<32;d++){
    int supp=0;
    for(int i=0;i<16;i+=2)supp|=discrepancy(i^h,d)<<(i/2);
    if(supp&~S)continue;
    if(!b)b=d;else if(!c)c=d;else assert(d==(b^c));
   }
   for(int r=0;r<(b?64:1);r++)for(int t=0;t<(c?64:1);t++){
     int supp=0,price=224*8*(lo[0]+lo[1]);
     for(int i=0;i<16;i+=2){
       int l=i^h;
       s[l]=u^(discrepancy(l,b)?r:0)^(discrepancy(l,c)?t:0);
       if(s[l]!=u)supp|=1<<(i/2);
       price+=224*(low(a,s[l])-lo[a]);
     }
     if(supp!=S||price>C)continue;
     for(int z=0;z<64;z++){
       for(int i=0;i<16;i+=2){
         int l=i^h^1;
         s[l]=z^(discrepancy(l,b)?r:0)^(discrepancy(l,c)?t:0);
       }
       put();
     }
   }
  }
 }
}
int main(){
 int z=0;
 for(int i=0;i<16;i++){L[i]=__builtin_popcount(i)>=3||i==0;if(!L[i])labels[z++]=i;}
 for(int i=0;i<16;i++)if(L[i])labels[z++]=i;
 for(int y=0;y<64;y++){int k=__builtin_popcount(y);A[y]=k==0||k>=5;Q[y]=(k+1)/2%2;}
 for(n=496;n<=528;n+=32){
   for(int i=0;i<16;i++)al[i]=(i&1)^(n==528);
   C=(n==496?22400:27264);memset(cnt,0,sizeof cnt);fill(mn,mn+9,1000000);
   for(g=0;g<32768;g++){
    for(int y=0;y<64;y++)G[y]=A[y]^form(y,g);
    gamma();
    if(8*(lo[0]+lo[1])*224>C)continue;
    if(lo[0]==5)flat_check();
    int a=lo[0]==9;
    assert(lo[0]==1||lo[0]==5||(lo[0]==7&&lo[1]==7)||(lo[0]==9&&lo[1]==5));
    assert(count(W[a],W[a]+128,lo[a])==1);
    exceptional();
    normal();
   }
   if(n==496)assert(cnt[0]==0&&cnt[2]==3968&&mn[2]==22880&&cnt[3]==0);
   else assert(cnt[0]==8640&&mn[0]==32752&&cnt[2]==422080&&mn[2]==23344
      &&cnt[3]==256&&cnt[4]==128&&cnt[5]==1536);
   cout<<"n="<<n<<" exceptional "<<cnt[0]<<" common "<<cnt[2]<<" surviving Delta "<<cnt[3]
       <<" even "<<cnt[4]<<" lifts "<<cnt[5]<<endl;
 }
}
