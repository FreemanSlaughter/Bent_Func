// Classify sections of weight 260 and 264 by signed transform comparison.
#define TEN_SECTIONS
#include "check_quartic8.cpp"

using Arr=array<int,256>;
using Word=array<int,1024>;
int nreps=0;
long long checks[2];
// Walsh transforms indexed by ten-bit masks.
void walsh(Word& f){
 for(int p=1;p<1024;p*=2)for(int i=0;i<1024;i++)if(!(i&p)){
  int a=f[i], b=f[i+p];f[i]=a+b;f[i+p]=a-b;
 }
}
Word targets[2];
int pairing(int x,int y){return par((((x&341)<<1)^((x&682)>>1))&y);}
const int lens[2][3]={{6,2,2},{4,4,2}};
void prepare(){
 for(int id:{0,1}){
  Word r,br;
  int w=0;
  for(int x=0;x<1024;x++){
   int u=x,m=id?0:-2;
   for(int k=0;k<3;k++){
    int n=lens[id][k];
    m+=(id&&k==2?-1:1)*((wt(u&((1<<n)-1))+1)/2);
    u>>=n;
   }
   int b=((m+4)%4==0 || (m+4)%4==3);
   r[x]=(m+4)%2?-1:1;
   br[x]=r[x]*b;
   w+=b;
  }
  assert(w==260+4*id);
  walsh(r);walsh(br);
  for(int i=0;i<1024;i++){
   assert(abs(r[i])==32);
   targets[id][i]=r[i]*br[i]/32;
  }
  assert(targets[id][0]==(id?92:80));
 }
}
void verify(int id,const Word& f){
 int center=-1;
 vector<int> markers;
 for(int i=0;i<1024;i++){
  if(f[i]==(id?92:80)){assert(center==-1);center=i;}
  if(f[i]==(id?-84:-88)||f[i]==(id?-68:-72))markers.push_back(i);
 }
 assert(markers.size()==13 && center>=0);
 for(auto &x:markers)x^=center;
 // Incidence graph of the exceptional covectors.
 vector<vector<int>> blocks;
 for(int a:markers){
  for(auto &v:blocks)if(pairing(a,v.front())){
    v.push_back(a);goto done;
  }
  blocks.push_back({a});
  done:;
 }
 sort(blocks.begin(),blocks.end(),[](const auto&a,const auto&b){return a.size()>b.size();});
 assert(blocks.size()==3);
 int basis[10],k=0;
 for(int i=0;i<3;i++){
  int n=lens[id][i];
  assert((int)blocks[i].size()==n+1);
  for(int t=0;t<n;t++){
   int a=blocks[i][t];
   for(int j=0;j<k;j++)assert(pairing(a,basis[j])==(j>=k-t));
   basis[k++]=a;
  }
 }
 assert(k==10);
 int map[1024]={center};
 for(int i=1;i<1024;i++){
  map[i]=map[i^lo(i)]^basis[__builtin_ctz(i)];
  assert(f[map[i]]==targets[id][i]);
 }
 checks[id]++;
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
const int cap=264;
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
        if(s==260||s==264){
          int sign=(h?8:0)^(z0&1?10:0)^(z0&2?12:0)^(flip?15:0);
          candidate((s-260)/4,get(i),get(j),get(k),bsign(sp,b,{t,u,l,l^a,l^c,sign}));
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
 for(int i=0;i<2;i++){
  cout<<"Weight "<<260+4*i<<" signed comparisons "<<checks[i]<<" all equivalent"<<endl;
  assert(checks[i]==(i?906120:545988));
 }
}
