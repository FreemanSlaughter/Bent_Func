// Enumerate the small-weight extensions of the eight-variable sections.
// See quartic10.md. The shared main calls classify() and totals() below.
#define TEN_SECTIONS
#include "check_quartic8.cpp"

int peak[270], maxbias[270];
using Arr=array<int,256>;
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
// Compute the largest coefficient and the sum of the excess over 32 (weight 260) or 44 (other weights).
int hi(int weight,const Arr&a,const Arr&b,const Arr&c,const Arr&d){
 int r=0;
 for(int k=0;k<256;k++){
  int x=a[k],y=b[k],z=c[k],w=d[k];
  for(int t:{x+y+z-w,x-y+z+w,x+y-z+w,-x+y+z+w}) {r+=max(0,t-(weight==260?32:44));peak[weight]=max(peak[weight],t);}
 }
 return r;
}
map<array<int,4>,long> summary5;
int nreps=0;
const int cap=268;
void classify(int sp,int d,int b){
 static int last=-1;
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
        summary5[{X.w,Y.w,Z.w,t}]++;
        if(s==232||s==260||s==264||s==268){
          int sign=(h?8:0)^(z0&1?10:0)^(z0&2?12:0)^(flip?15:0);
          int val=hi(s,get(i),get(j),get(k),bsign(sp,b,{t,u,l,l^a,l^c,sign}));
          maxbias[s]=max(maxbias[s],val);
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
 cout<<"Eight-bit parameter sets with a section through 62: "<<nreps<<endl;
 map<int,long> counts;
 for(auto [x,c]:summary5){
   int t=accumulate(x.begin(),x.end(),0);
   counts[t]+=c;
   if(t==232) cout<<"Minimum quartet "<<x[0]<<" "<<x[1]<<" "<<x[2]<<" "<<x[3]<<endl;
 }
 const map<int,long> expected={{232,2704},{260,545988},{264,906120},{268,799724}};
 assert(counts==expected);

 for(auto [t,c]:counts)cout<<"Weight "<<t<<" records "<<c<<" peak "<<peak[t]<<" excess "<<maxbias[t]<<endl;
 assert(peak[232]==12 && peak[260]==80 && peak[264]==92 && peak[268]==96);
 assert(maxbias[232]==0 && maxbias[260]==48 && maxbias[264]==48 && maxbias[268]==156);
}
