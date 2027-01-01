// Classify sections of weight 276 by signed transform comparison.
#define TEN_SECTIONS
#include "check_quartic8.cpp"

using Arr=array<int,256>;
using Word=array<int,1024>;
int nreps=0;
long long checks[4];
// Walsh transforms indexed by ten-bit masks.
void walsh(Word& f){
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(!(i&p)){
  int a=f[i], b=f[i+p];f[i]=a+b;f[i+p]=a-b;
 }
}
Word targets[4];
int pairing(int x,int y){return par((((x&341)<<1)^((x&682)>>1))&y);}

#include "model276.hpp"
void prepare(){
 for(int m=1;m<=2;m++){
   Word r,br;int w=0;
   for(int x=0;x<1024;x++){
     r[x]=1-2*q276(m,x);
     w+=B276(m,x);
     br[x]=r[x]*B276(m,x);
   }
   assert(w==276);
   walsh(r);walsh(br);
   for(int i=0;i<1024;i++){assert(abs(r[i])==32);targets[m][i]=r[i]*br[i]/32;}
 }
}
void verify(int,const Word& f){
 int u[10]={},m=0,center=-1;
 // Identify model and unique origin.
 for(int i=0;i<1024;i++)if(f[i]==64||f[i]==-32||f[i]==112){
   if(f[i]==64){m=1;center=i;break;}
   if(f[i]==112)m=2;
   if(f[i]==-32)center=i;
 }
 assert(m&&center>=0);
 int a=0,b=0,c=0,d=0,mid[4];

 for(int i=0;i<1024;i++){
   int v=i^center;
   if(f[i]==(m==1?-80:112)){if(a++<4)u[a-1]=v;}
   if(m==1){
     if(f[i]==40){if(b++<2)u[b+3]=v;}
     if(f[i]==-40){assert(c<2);u[c++?9:6]=v;}
     if(f[i]==-56){assert(d<4);mid[d++]=v;}
   }else if(f[i]==-88){
     int j=0;
     for(;j<b;j++)if(pairing(u[4+2*j],v)){
       if(!u[5+2*j])u[5+2*j]=v;
       break;
     }
     if(j==b){assert(b<3);u[4+2*b++]=v;}
   }
 }
 assert(a==5);
 if(m==1){
   assert(b==3&&c==2&&d==4);
   for(int i:mid){int j=pairing(u[6],i)?7:8;if(!u[j])u[j]=i;}
 }else assert(b==3);
 for(int i=0;i<10;i++)for(int j=0;j<i;j++){
   int p=(i<4||i/2==j/2);
   assert(pairing(u[i],u[j])==p);
 }
 int sub[1024]={center};
 assert(f[center]==targets[m][0]);
 for(int k=1;k<1024;k++){
   sub[k]=sub[k^lo(k)]^u[__builtin_ctz(k)];
   assert(f[sub[k]]==targets[m][k]);
 }
 checks[m]++;
}
Arr bsign(int sp,int b,Hit X){
  Arr t;
  int h[4]={X.a,X.b,X.c,X.a^X.b^X.c};
  for(int x=0;x<256;x++){
    int s=0;
    for(int k=0;k<4;k++){
      int a0=((k&1)?b:0)^((k&2)?sp:0)^((k==3)?q6:0)^q6;
      s+=H[X.u^a0][(x&63)^h[k]]*(X.k>>k&1?-1:1)*(k==3?-1:1)*(par(k&(x>>6))?-1:1);
    }
    t[x]=(16-s*(q(x)?-1:1))/2;
  }
  return t;
}
void candidate(int id,const Arr&a,const Arr&b,const Arr&c,const Arr&d){
 Word f;
 for(int k=0;k<256;k++){
  int x=a[k],y=b[k],z=c[k],w=d[k];
  f[k]=x+y+z-w;f[k+256]=x-y+z+w;f[k+512]=x+y-z+w;f[k+768]=-x+y+z+w;
 }
 verify(id,f);
}
const int cap=276;
void classify(int sp,int d,int b){
 static int last=-1;
 static bool once=(prepare(),true); (void)once;
 if(last!=d){prep(d);last=d;}
 auto v=scan(sp,b,62);
 if(v.empty())return;
 nreps++;
 auto W=scan(sp,b,(cap-2*v[0].w)/2);
 vector<Arr> saved(W.size());
 vector<bool> done(W.size());
 auto get=[&](int i)->const Arr&{
  if(!done[i])saved[i]=bsign(sp,b,W[i]),done[i]=true;
  return saved[i];
 };
 for(int i=0;i<(int)W.size()&&W[i].w<=62;i++)for(int j=i;j<(int)W.size()&&W[i].w+3*W[j].w<=cap;j++)
   for(int k=j;k<(int)W.size()&&W[i].w+W[j].w+2*W[k].w<=cap;k++){
    auto& X=W[i];auto& Y=W[j];auto& Z=W[k];
    int low=Z.w,high=cap-X.w-Y.w-Z.w;
    int p=(q6|(1<<27))^X.polar()^Y.polar()^Z.polar();
    int u=p&32767, v=u^b, w=u^sp, r=v^sp^q6;
    int a=p>>15&63,c=p>>21&63,h=p>>27;
    if(mx[u]+mx[v]+mx[w]+mx[r]<256-2*high)continue;
    for(int l=0;l<64;l++){
     int y=H[u][l],z=H[v][l^a],e=H[w][l^c],f=(h?-1:1)*H[r][l^a^c];
     int z0=0;
     for(int m:{y+z+e+f,y-z+e-f,y+z-e-f,y-z-e+f}){
       for(int flip=0;flip<2;flip++){
       int t=(256-(flip?-m:m))/2;
       if(t>=low&&t<=high){
        int s=cap-high+t;
        if(s==276){
          int sign=(h?8:0)^(z0&1?10:0)^(z0&2?12:0)^(flip?15:0);
          candidate(1,get(i),get(j),get(k),bsign(sp,b,{t,u,l,l^a,l^c,sign}));
        }
       }
       }
       z0++;
     }
    }
   }
}
void totals(){
 assert(nreps==21891);
 assert(checks[1]==11949188&&checks[2]==557220);
 for(int m=1;m<=2;m++)cout<<"Class "<<m<<": "<<checks[m]<<" equivalent records"<<endl;
}
