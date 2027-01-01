// Classify sections of weight 272 by signed transform comparison.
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

#include "model272.hpp"
void prepare(){
 for(int m=1;m<=3;m++){
   Word r,br;int w=0;
   for(int x=0;x<1024;x++){
     r[x]=1-2*q272(m,x);
     w+=B272(m,x);
     br[x]=r[x]*B272(m,x);
   }
   assert(w==272);
   walsh(r);walsh(br);
   for(int i=0;i<1024;i++){assert(abs(r[i])==32);targets[m][i]=r[i]*br[i]/32;}
 }
}
void verify(int,const Word& f){
 vector<int>a,b,c;
 for(int i=0;i<1024;i++){
   if(f[i]==-84)a.push_back(i);
   if(f[i]==-60)b.push_back(i);
   if(f[i]>80)c.push_back(i);
 }
 int m=(a.size()==8?1:a.size()==6?2:3);
 if(m==3)assert(a.size()==11);
 int center=0,u[10],group[10];
 if(m==2){
   assert(b.size()==6);
   center=b.front(); b.erase(b.begin());
   for(auto&x:b)x^=center;
   for(int i=0;i<6;i++)u[i]=a[i]^center;
   sort(b.begin(),b.end());
   do{
     if(f[center^b[0]^b[2]^u[0]]==-20&&f[center^b[3]^b[4]^u[0]]==-20)break;
   }while(next_permutation(b.begin(),b.end()));
   for(int i=0;i<4;i++)u[6+i]=b[i];
   fill(group,group+10,0);
 }else{
   assert(c.size()==3);
   for(int v:c)center^=v;
   vector<vector<int>> sizes;
   for(int i=0;i<1024;i++)if(abs(f[i])>=80 && f[i]<0 && i!=center){
     int x=i^center;
     bool seen=false;
     for(auto& g:sizes)if(pairing(x,g[0])){g.push_back(x);seen=true;break;}
     if(!seen)sizes.push_back({x});
   }
   sort(sizes.begin(),sizes.end(),[](auto&g,auto&h){return g.size()>h.size();});
   sizes.push_back(c);
   int t=0;
   for(int g=0;g<(int)sizes.size();g++){
     auto&v=sizes[g];
     for(int i=0;i+1<(int)v.size();i++){
       assert(t<10);
       group[t]=g;
       u[t++]=v[i]^(g+1==int(sizes.size())?center:0);
     }
   }
   assert(t==10);
   // Class 1 has positive markers in its middle block.
   if(m==1){swap(u[6],u[8]);swap(u[7],u[9]);}
 }
 for(int i=0;i<10;i++)for(int j=0;j<i;j++){
   int p=q272(m,0)^q272(m,1<<i)^q272(m,1<<j)^q272(m,(1<<i)|(1<<j));
   assert(p==(group[i]==group[j]));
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
const int cap=272;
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
        if(s==272){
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
 for(int m=1;m<=3;m++)cout<<"Class "<<m<<": "<<checks[m]<<" equivalent records"<<endl;
 assert(checks[1]+checks[2]+checks[3]==5833972);
}
