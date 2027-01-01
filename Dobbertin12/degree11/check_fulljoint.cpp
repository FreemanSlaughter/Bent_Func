// Simultaneous slopes in full variation at weight 1024. See fulljoint.md.
// Input: open1024.csv, including its header. Assertions must be enabled.
#include <bits/stdc++.h>
using namespace std;
using Word=uint32_t;
using Forms=array<int,5>;
using TS=array<int,8>;
constexpr int N=1024, q=1, cutoff=56304, INF=1000000;
int mon[10],idx[32],h[N],rad[N][32];
Word aff[64],qua[N];
int pc(unsigned x){return __builtin_popcount(x);}
int ls(int x){return __builtin_ctz(x);}
int low(int x){return x&-x;}
int iweight(int x){return 16-(16>>h[x]);}
int type5(int x){return h[x]*3+h[x^q];}
int image(int p,int d){int r=0;while(p){int m=mon[ls(p)];p&=p-1;int a=low(m),b=m^a;if(d&a)r^=b;if(d&b)r^=a;}return r;}
void init_aff(){
 for(int a=0;a<64;a++)for(int x=0;x<32;x++)if(pc(a&x)%2^(a>>5))aff[a]|=1u<<x;
 for(int a=1;a<N;a++){
  int m=mon[ls(a)];
  qua[a]=qua[a&(a-1)]^(aff[low(m)]&aff[m^low(m)]);
 }
}
int code(TS z){int v=0;for(int i=1;i<8;i++)v=v*9+type5(z[i]);return v;}

void init(){
 int count=0;
 for(int a=1;a<32;a++)if(pc(a)==2)mon[count]=a,idx[a]=count++;
 for(int i=0;i<N;i++){
  int z=0;
  for(int t=0;t<32;t++){rad[i][t]=image(i,t);z+=!rad[i][t];}
  h[i]=(5-ls(z))/2;
 }
 init_aff();
}
int wedge2(int a,int b){
 int v=0;
 for(;a;a&=a-1)for(int j=b;j;j&=j-1)
   if(low(a)!=low(j))v^=1<<idx[low(a)^low(j)];
 return v;
}
map<int,int> match;
// Orbits of the ordered polar triple and the two ordered quotient covectors.
vector<Forms> getforms(int m){
 vector<array<int,1024>> ag;
 vector<array<int,32>> lin;
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(i!=j&&((i<2&&j<2)||i>=2)){
   array<int,32> L={};
   for(int a=0;a<32;a++)L[a]=a^((a>>i&1)<<j);
   array<int,1024> G={};
   for(int a=1;a<N;a++){
    int u=mon[ls(a)],x=L[low(u)],y=L[u^low(u)];
    int z=G[a&(a-1)];
    for(;x;x=x&(x-1))for(int v=y;v;v=v&(v-1))if(low(v)!=low(x))z^=1<<idx[low(x)^low(v)];
    G[a]=z;
   }
   assert(G[q]==q);ag.push_back(G);lin.push_back(L);
 }
 using Key=unsigned long long;
 auto key=[](Forms f){Key k=0;for(int i:f)k=k*1024+i;return k;};
 unordered_set<Key> seen;
 vector<Forms> out;

 int target=-1;
 for(auto [t,i]:match)if(i==m)target=t;
 assert(target>=0);
 TS types={};
 for(int i=7;i>0;i--){types[i]=target%9;target/=9;}
 for(int P=0;P<N;P++)if(type5(P)==types[1])
 for(int Y=0;Y<N;Y++)if(type5(Y)==types[2]&&type5(P^Y)==types[3])
 for(int S=0;S<N;S++)if(type5(S)==types[4]){
  TS z={0,P,Y,P^Y,S,P^S,Y^S,P^Y^S};
  int t=code(z);
  if(!match.count(t)||match[t]!=m)continue;
  for(int b=4;b<32;b+=4)for(int c=4;c<32;c+=4)if(b!=c){
   Forms F={P,Y,S,b,c}; if(seen.count(key(F)))continue;
   out.push_back(F);seen.insert(key(F));vector<Forms> stack={F};
   while(!stack.empty()){
    auto a=stack.back();stack.pop_back();
    for(int i=0;i<(int)ag.size();i++){
     auto& g=ag[i];auto&l=lin[i];
     Forms u={g[a[0]],g[a[1]],g[a[2]],l[a[3]]&28,l[a[4]]&28};
     if(seen.insert(key(u)).second)stack.push_back(u);
    }
   }
  }
 }
 return out;
}
int weight[1024][32];
int jtab[32][32][32],jt[32],jlow;
int jzero[32][32];
void prepare(){
 for(int p=0;p<N;p++)for(int i=0;i<32;i++){
   int f=pc(qua[p]^aff[i]);weight[p][i]=min(f,32-f);
 }
}
// J minima indexed by i,j,i+j+k. The xor on t=1 must be k.
void joinJ(TS z){
 for(int u=0;u<32;u++)for(int v=0;v<32;v++){
  int lo=INF;for(int a=0;a<32;a++){
   int t[]={0,u,v,u^v,a,u^a,v^a,u^v^a};
   int cost=0;for(int i=1;i<8;i++)cost+=weight[z[i]][t[i]];
   lo=min(lo,cost*63);
  }
  jzero[u][v]=lo;
 }
 int m[32][32];int best=INF;
 for(int c=0;c<32;c++){
  for(int a=0;a<32;a++)for(int v=0;v<32;v++){
   int lo=INF;for(int u=0;u<32;u++)lo=min(lo,jzero[u][v]+126*(weight[z[1]][u^a]+weight[z[3]][u^v^c]));
   m[a][v]=lo;
  }
  for(int a=0;a<32;a++)for(int b=0;b<32;b++){
   int lo=INF;for(int v=0;v<32;v++)lo=min(lo,m[a][v]+126*weight[z[2]][v^b]);
   jtab[a][b][c]=lo;
  }
 }
 for(int a=0;a<32;a++){
  jt[a]=INF;
  for(int i=0;i<32;i++)for(int j=0;j<32;j++)for(int k=0;k<32;k++)
   jt[a]=min(jt[a],126*(weight[z[4]][i]+weight[z[5]][j]+weight[z[6]][k]+weight[z[7]][i^j^k^a]));
 }
 for(int i=0;i<32;i++)for(int j=0;j<32;j++)for(int k=0;k<32;k++){
  jtab[i][j][k]+=jt[i^j^k]+56*504;
  best=min(best,jtab[i][j][k]);
 }
 jlow=best;
}
struct Aff{Word x,y;int s,M,lower;};
Aff af[4][1024][4];
int cost(int,int,int,int);
void setup_aff(TS z,int c){
 int X=z[1]^((c&2)?q:0),Y=z[2]^((c&1)?q:0);
 // Verify that the product of the two quadratic lifts has degree <=3.
 Word xy=qua[X]&qua[Y];
 assert(!(pc(xy)&1));
 for(int i=1;i<32;i*=2)assert(!(pc(xy&~aff[i])&1));
 int A=0;for(int b=4;b<8;b++)A+=32*((1<<h[z[b]])+(c?(1<<h[z[b]^q]):0));
 int B=128*((1<<h[z[4]])+(c?(1<<h[z[4]^q]):0));
 for(int a=0;a<1024;a++){

  for(int k=0;k<4;k++){
   Word uu=qua[X]^aff[(a&31)^((k&1)?32:0)],vv=qua[Y]^aff[(a>>5)^((k&2)?32:0)];
   int s=32-pc(uu|vv), M=max((c?18:16)*s-A,18*s-B-(c?0:64));
   int price=cost(s,M,0,0);
   af[c][a][k]={uu,vv,s,M,price};

  }
 }
}
int d7[32][32][4];
// Derivative half-rank lower bound on the seven-space, converted to weight.
int contraction(int P,int R,int K,int L){
 // form b P + c R + bc K + y0 y1 L, L uses the last 3 residual covectors
 if(!(P|R|K|L))return 0;
 int best=16;
 for(int j=1;j<128;j++){
   int e=j&31;
   int G=((j&32)?P:0)^((j&64)?R:0)^(__builtin_parity(L&e)?1:0)^wedge2(rad[1][e],L);
   int X=rad[P][e]^((j&64)?K:0),Y=rad[R][e]^((j&32)?K:0),Z=__builtin_parity(K&e);
   int r=h[G];
   if(Z)r=1+h[G^wedge2(X,Y)];
   else{
     unsigned u=0,v=0;
     for(int a=1;a<32;a++)if(!rad[G][a]){if(__builtin_parity(X&a))u|=1u<<a;if(__builtin_parity(Y&a))v|=1u<<a;}
     r+=bool(u)+bool(v&&u!=v);
   }
   if(r==3)return 28;
   if(r==2)best=24;
 }
 return best;
}
void delta(TS z,int B,int Cc){
 for(int k=0;k<32;k++)for(int l=0;l<32;l++)for(int t=0;t<4;t++){
  d7[k][l][t]=126*contraction(z[1]^wedge2(B,l)^(t&1?1:0),z[2]^wedge2(Cc,l)^(t&2?1:0),k^(t&1?Cc:0)^(t&2?B:0),l&28);
 }
}
// For degree <=3 these ten parities give the complementary two-form.
int cub(Word f){
 int g=0;for(int i=0;i<10;i++)if(pc(f&~(aff[low(mon[i])]|aff[mon[i]^low(mon[i])]))&1)g^=1<<i;
 return h[g]==0?0:h[g]==1?4:6;
}
int cost(int s,int M,int p,int d){
 int t=max(0,(M-2*p)/36),price=INF;
 for(int e=t;e<=t+1;e++)price=min(price,126*(32-s)+252*e+max(126*p,108*p+9*(M-36*e))+108*max(0,d-e));
 return price;
}
int fl[4][32][2][1024],mi[4],ld[4][32][2];
// Precompute the preliminary affine prices by L, mismatch bit, and slope pair.
void affine(TS z,int a){
 setup_aff(z,a);mi[a]=INF;
 for(int l=0;l<32;l++)for(int e=0;e<2;e++)ld[a][l][e]=INF;
 for(int n=0;n<1024;n++){
  for(int l=0;l<32;l++){
   int f0=INF,f1=INF;
   for(auto [x,y,s,M,unused]:af[a][n]){
    Word f=x&y;
    int p=cub(f^(qua[q]&aff[l]));
    int d=pc(~(x|y)&aff[l]);
    int c0=cost(s,M,p,max(0,d-p)),c1=cost(s,M,p,max(0,s-d-p));
    f0=min(f0,c0);f1=min(f1,c1);
   }
   fl[a][l][0][n]=f0;fl[a][l][1][n]=f1;
   ld[a][l][0]=min(ld[a][l][0],f0);ld[a][l][1]=min(ld[a][l][1],f1);
   mi[a]=min({mi[a],f0,f1});
  }
 }
}
int mcase;
int pol(Word f){
 int res=0;
 for(int i=0;i<10;i++){int t=mon[i];Word m=(1u<<t)|1|(1u<<low(t))|(1u<<(t^low(t)));if(pc(f&m)&1)res|=1<<i;}
 return res;
}
// Refine surviving data at each completion D, epsilon and common polar H.
int actual(TS z,int b,int c,int k,int l,int t,int e,int i,int j,int n,int w,int w1,int price,int x){
 int v[4]={n^32*w,(i^n)^32*w1,(w1^k^b^c^n^w)^32*(w^j),(i^w1^k^c^n^w)^32*(j^w1^c)};
 // Independent check of the encoding using the label slopes directly.
 int cross=w1^w^b;
 for(int a=0;a<4;a++){
   int V=n^((a&1)?i:0)^((a&2)?(cross^k):0);
   int U=w^((a&1)?cross:0)^((a&2)?j:0);
   int Qs=((a&1)?b:0)^((a&2)?c:0);
   assert(v[a]==((V^((a&2)?Qs:0)) + 32*(U^((a&1)?Qs:0))));
 }
 assert(l<4);
 int best=INF,prune=0;
 for(int a=0;a<4;a++)prune+=fl[a][l][e^__builtin_parity((t^3)&a)^(a==3)][v[a]];
 Word Q=qua[q];
 for(int d=4;d<32;d+=4)if(d!=b&&d!=c&&d!=(b^c)){
  for(int eps=0;eps<2;eps++){
   int gv[4];
   for(int a=0;a<4;a++){
    Word ff=(Q^aff[d^(a&1?b:0)^(a&2?c:0)])&aff[l^32*(eps^__builtin_parity(t&a))];
    gv[a]=z[4]^z[3]^z[a]^pol(ff);
   }
   for(int H=0;H<1024;H++){
    int y=0;for(int a=0;a<4;a++)y+=iweight(gv[a]^H);
    int val=price+504*16+max(x,126*y);
    if(val+prune>cutoff)continue;
    for(int a=0;a<4;a++){
     int b0=e^__builtin_parity((t^3)&a);
     Word u1=aff[l^32*b0];
     Word U=qua[H]^((Q^aff[(a&1?b:0)^(a&2?c:0)])&u1);
     int low0=INF;
     for(auto [r,s,h,M,base]:af[a][v[a]]){
      if(base+val>cutoff)continue;
      Word Z=~(r|s),gg=U^u1^((a&2?~r:r)&(a&1?~s:s));
      for(int f=0;f<64;f++){
       int p=pc(gg^aff[f]),dd=pc((U^aff[f])&Z);
       low0=min(low0,cost(h,M,p,dd));
      }
     }
     val+=low0;if(val>cutoff)break;
    }
    if(val<=cutoff){
     best=min(best,val);
    }
   }
  }
 }
 return best;
}
int jointbest=INF;
long long count_t=0;
// Combine the two halves, with early exits only at strict budget violations.
int simple(TS z,int B,int Cc,int jfloor){
 jointbest=INF;count_t=0;
 for(int k=0;k<32;k++){
  vector<array<int,3>> ds;int J=INF;
  for(int i=0;i<32;i++)for(int j=0;j<32;j++){
   int v=max(jfloor,jtab[i][j][i^j^k])+16*504; J=min(J,v);
   ds.push_back({v,i,j});
  }
  sort(ds.begin(),ds.end());
  for(int l=0;l<32;l++)for(int t=0;t<4;t++)for(int e=0;e<2;e++){
    int x=d7[k][l][t];
    if(J+x+mi[0]+mi[1]+mi[2]+mi[3]>cutoff)continue;
    int *a_p[4],lb=x;
    for(int a=0;a<4;a++){
      int eps=e^__builtin_parity((t^3)&a)^(a==3);
      a_p[a]=fl[a][l][eps];lb+=ld[a][l][eps];
    }
    if(lb+J>cutoff)continue;
    auto f0=a_p[0],f1=a_p[1],f2=a_p[2],f3=a_p[3];
    for(auto [v,i,j]:ds){
      if(v+lb>cutoff)break;
      int rem=cutoff-x-v;
      for(int w1=0;w1<32;w1++){
       for(int w0=0;w0<32;w0++){
        for(int n0=0;n0<32;n0++){
         int n2=n0^w0^w1^k^B^Cc;
         int p2=f2[n2^32*(w0^j)],p3=f3[(n2^i^B)^32*(j^w1^Cc)];
         int p0=f0[n0^32*w0],p1=f1[(i^n0)^32*w1];
         if(p0+p1+p2+p3>rem)continue;
         count_t++;
         int value=actual(z,B,Cc,k,l,t,e,i,j,n0,w0,w1,v-16*504,x);
         if(value<=cutoff)cout<<"left "<<z[1]<<" "<<z[2]<<" "<<z[4]<<" "<<mcase<<" "<<B<<" "<<Cc<<" "<<k<<" "<<l<<" "<<t<<" "<<e<<" "<<i<<" "<<j<<" "<<n0<<" "<<w0<<" "<<w1<<" "<<v-16*504<<" "<<x<<" "<<p0+p1+p2+p3<<" "<<value<<endl;
         jointbest=min(jointbest,value);
        }
       }
      }
    }
  }
 }
 return jointbest;
}
int main(){
 init();prepare();
 string line;getline(cin,line);
 for(int i=1;getline(cin,line);i++){
  if(i<10||i>17)continue;
  replace(line.begin(),line.end(),',',' ');istringstream in(line);
  int r,h,t=0;in>>r>>h;assert(r==2&&h>=2);
  for(int j=0;j<7;j++){int a;in>>a;t=9*t+3*(a/10)+a%10;}
  assert(in);match[t]=i;
 }
 for(mcase=10;mcase<=17;mcase++){
  auto v=getforms(mcase);int best=INF;
  long long total=0;
  for(auto [P,Y,S,b,c]:v){
   TS z={0,P,Y,P^Y,S,P^S,Y^S,P^Y^S};
   joinJ(z);
   for(int k=0;k<4;k++)affine(z,k);
   delta(z,b,c);
   best=min(best,simple(z,b,c,jlow));total+=count_t;
  }
  const int nt[]={4,4,19,4,19,19,19,42}, ns[]={1632,0,0,0,640,0,64,64};
  assert(v.size()==unsigned(nt[mcase-10]) && total==ns[mcase-10]);
  assert((best<=cutoff)==(mcase==17));
  cout<<"row "<<mcase<<" tuples "<<v.size()<<" preliminary "<<total<<" survives "<<(best<=cutoff)<<endl;
 }
}
