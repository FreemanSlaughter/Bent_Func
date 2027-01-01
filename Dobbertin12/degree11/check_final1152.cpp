#include<bits/stdc++.h>
using namespace std;
using U=unsigned;
int wt(U a){return __builtin_popcount(a);}
U x[6],a[64],p[1024],T,S;
int bnd(int n,int k){
 int b=sqrt(n);if((b^n)&1)b--;
 return max(0,2160*n/(1<<k)-32*(120*b+120*(n-b*b)/(2*b+2)));
}
struct Flat{U d[16];uint64_t M;int h;};
vector<Flat> V;
void build(Flat z){
 int n=__builtin_popcountll(z.M);
 if(n>=4)V.push_back(z);
 if(n>=16)return;
 for(int i=z.h+1;i<64;i++)if(!(z.M>>i&1)){
   uint64_t w=z.M,ext=0;
   while(w){int j=__builtin_ctzll(w);w&=w-1;ext|=1ULL<<(j^i);}
   if(__builtin_ctzll(ext)!=i)continue;
   Flat q=z;q.h=i;q.M|=ext;
   for(int m=0;m<n;m++){q.d[n+m]=q.d[m]&a[i];q.d[m]&=~a[i];}
   build(q);
 }
}
int main(){
 x[5]=~U(0);for(int i=0;i<5;i++)for(int j=0;j<32;j++)if(j>>i&1)x[i]|=U(1)<<j;
 for(int i=0;i<6;i++)for(int j=0;j<(1<<i);j++)a[j+(1<<i)]=a[j]^x[i];
 int b=1;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){U h=x[i]&x[j];for(int k=0;k<b;k++)p[b+k]=p[k]^h;b*=2;}
 T=(x[0]&x[1])^x[0]^x[1]^(x[2]&x[3]);S=T^x[4];
 Flat z{};z.d[0]=~U(0);z.M=1;build(z);
 int pen[21]; for(int i=0;i<=20;i++)pen[i]=bnd(i,0);
 cout<<"Affine subspaces "<<V.size()<<endl;int min0=999999,minz=999999,minp=999999;
 for(int j=1;j<1024;j++){
   int m=32;for(U w:a)m=min(m,wt(w^p[j]));
   if(m>8)continue;
   int A=999999,B=A,C=A;
   for(auto &f:V){
     if((12-wt(f.d[0]&~T))*1680>max(A,B))continue;
     int n=__builtin_popcountll(f.M);
     uint64_t seen=0;
     for(int i=0;i<64;i++)if(!(seen>>i&1)){
       uint64_t w=f.M;while(w){int k=__builtin_ctzll(w);w&=w-1;seen|=1ULL<<(i^k);}
       U y=a[i]^p[j],g=f.d[0]&~y;
       int cost=(12-wt(g&~T))*1680+wt(g&T)*1920+pen[wt(f.d[0]&T&y)];
       for(int r=1;r<n;r++){U t=f.d[r]&T;cost+=pen[wt(t&y)]+pen[wt(t&~y)];}
       A=min(A,cost);if(f.M&0xffff0000ffff0000ULL)B=min(B,cost);
     }
   }
   for(U w:a)for(U v:a){
     U y=w^p[j];
     int loss=840*wt((y|v)&~S);
     int good=wt(~(y|v)&S);
     int k=720*(16-good);
     for(U z:{y&~v,v&~y,y&v}){
        int n=wt(z&S);
        k=min(k,720*(16-n)+bnd(n,1));
     }
     C=min(C,loss+840*good+k);
   }
   min0=min(A,min0);minz=min(B,minz);minp=min(A+C,minp);
 }
 cout<<"Zero side, with slope, joint outside /3360: "<<min0<<" "<<minz<<" "<<minp<<endl;
 assert(min0+17*3360+5*3360>361*240);
 assert(minz+17*3360+4*3360>361*240);
 assert(minp+18*3360>361*240);
}
