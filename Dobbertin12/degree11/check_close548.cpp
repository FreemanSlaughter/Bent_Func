// Exhaustive punctured-row enumeration for close548.md. Supply an output filename.
#include<bits/stdc++.h>
using namespace std;
using T=uint64_t;
T bit(int i){return 1ull<<i;}
int wt(T a){return __builtin_popcountll(a);}
int par(T a){return __builtin_parityll(a);}
T C=0,F[128],G[32768],Gam[32768],mono[64];
int Ed[15];
T b3,b2,b4;
T anf(T a){
 for(int j=0;j<6;j++)a^=(a&~F[1<<j])<<(1<<j);
 return a;
}
T s2(T a){
 T b=0;
 for(a&=b2;a;a&=a-1){
   int i=__builtin_ctzll(a);
   for(T c=a&(a-1);c;c&=c-1){
     int j=__builtin_ctzll(c);if(!(i&j))b^=bit(i|j);
   }
 }
 return b;
}
int get(T a){int g=0;for(int i=0;i<15;i++)g+=(a>>Ed[i]&1)<<i;return g;}
int orb[32768];
vector<int> pts;
void init(){
 int k=0;
 for(int i=0;i<64;i++){
   if(wt(i)<=1||i==63)C|=bit(i);
   else pts.push_back(i);
   if(wt(i)==2)Ed[k++]=i,b2|=bit(i);
   if(wt(i)==3)b3|=bit(i);
   if(wt(i)==4)b4|=bit(i);
   for(int x=0;x<128;x++)if(par(i&x)^(x>>6))F[x]|=bit(i);
   for(int x=0;x<64;x++)if((x&i)==i)mono[i]|=bit(x);
 }
 for(int p=1;p<32768;p++){
   G[p]=G[p&(p-1)]^mono[Ed[__builtin_ctz(p)]];
   Gam[p]=anf(s2(anf(G[p])));
 }
 vector<int>Cpt;for(int x=0;x<64;x++)if(C>>x&1)Cpt.push_back(x);
 memset(orb,-1,sizeof orb);
 for(int g=0;g<32768;g++)if(orb[g]<0){
   queue<int>q;q.push(g);orb[g]=g;
   while(q.size()){
      int h=q.front();q.pop();
      for(int i=0;i<7;i++){
         swap(Cpt[i],Cpt[i+1]);
         T x=0;int c=Cpt[0];
         for(int y=0;y<64;y++){
            int z=c;
            for(int w=y;w;w&=w-1)z^=c^Cpt[1+__builtin_ctz(w)];
            if((G[h]>>z)&1)x|=bit(y);
         }
         int j=get(anf(x));
         if(orb[j]<0)q.push(j),orb[j]=g;
         swap(Cpt[i],Cpt[i+1]);
      }
   }
 }
}
struct Row{T v,c,d;int w;};
unordered_map<T,vector<Row>>table;
void row(T v,int n,int p,int c){
 T y=v;
 for(int i=0;i<6;i++)if((c>>i)&1)y|=bit(1<<i);
 if(wt(y)%2)y|=1;
 for(int j=0;j<2;j++){
   T a=anf(y);assert(!(a&~(b2|b3|b4|(C^bit(63)))));
   if(n<5||!(a&b4)||(a&b4)==b4)table[a&b4].push_back({v,a&b3,a&b2,n});
   y^=C;
 }
 if(n<5)for(;p<56;p++)row(v^bit(pts[p]),n+1,p+1,c^pts[p]);
}
int Q[16],A[16],tpat[64],qpat;
int g,p,m[16],H; // linear y->covectors, p=phi, H mask of nonzero shift
T R[16],base[16],vals[16],dt[16]; // Rows of pi' (without P terms)
T pol[64][64];   // homogeneous ANF of product
T bwt[16],basis[16];
long long nsol=0,ns=0,nk=0,nE=0,nm=0,nr=0;
ofstream fo;
void setup(){
  for(int i=0;i<16;i++){
    Q[i]=((wt(i)+1)/2)%2; A[i]=(i==0);
    if(Q[i])qpat|=1<<i;
  }
  for(int t=0;t<64;t++){
    int j=0;
    for(int i=0;i<16;i++)if(wt(i)==2){
      if(t>>j&1)for(int y=0;y<16;y++)if((y&i)==i)tpat[t]^=1<<y;
      j++;
    }
  }
  for(int i=0;i<64;i++)for(int j=0;j<64;j++)pol[i][j]=anf(F[i]&F[j])&b2;
}
using Z=array<T,16>;
void anfy(Z&v){
  for(int k=1;k<16;k*=2)for(int y=0;y<16;y++)if(k&y)v[y]^=v[y^k];
}
// Deduced affine e coefficients from parity, then check total degree.
void finish(int cost){
 nE++;
 T u=0;
 for(T a:vals)u^=a;
 int aff=0;
 while(aff<128&& ((u^F[aff]^G[g])&~C))aff++;
 if(aff==128)return;
 Z Y;
 for(int i=0;i<16;i++)Y[i]=vals[i];
 anfy(Y);
 for(int t=0;t<64;t++){
   int T0=tpat[t],parity=par(T0&qpat);
   // divided square of y part
   int dp=(((t>>5)&t)^((t>>4)&(t>>1))^((t>>3)&(t>>2)))&1;
   int h=aff^p^(64*dp)^(parity?(p^64):0);
   // e2 y2 condition
   bool ok=1;
   T ge=anf(G[g]);
   for(int i=1;i<16&&ok;i++)if(wt(i)==2){
     int a=i&-i, b=i^a;
     T aux=pol[m[a]][m[b]]^pol[p][h&63]^(anf(G[g]&F[p])&b2);
     // formula uses e2(g*A + g*Q) which cancel
     if(T0>>i&1)aux^=ge;
     // Y[i] is punctured. compare with R polar directly
     if((R[0]^R[a]^R[b]^R[i])!=aux)ok=0;
   }
   if(!ok)continue;
   nk++;
   // divided square from y-dependent e slopes. Include overlaps (lower terms).
   Z D2;
   for(int y=0;y<16;y++){
     T a=Gam[g],b=G[g];
     for(int v=y;v;v&=v-1){
       T j=F[m[v&-v]];
       a^=b&j;b^=j;
     }
     if(T0>>y&1)a^=b;
     D2[y]=a^(dp && y==15 ? ~T(0):0);
   }
   // discrepancy is a cubic if and only if its y ANF coefficients have e degree <= 3-wt(y).
   for(int l=0;l<16;l++){
     Z U,D,PI;
     int w=0;
     for(int y=0;y<16;y++){
        T K=G[g]^F[h^m[y]^((par(l&y)^(T0>>y&1))*64)];
        D[y]=K^C^(Q[y]?F[p]:0)^(A[y]?~T(0):0);
        w+=wt(D[y]);
        U[y]=D2[y]^(A[y]?(K^F[p]):0)^(Q[y]?K&~F[p]:0);
     }
     anfy(U);
     bool good=1;
     for(int y=15;y>=0;y--){
        T v=(U[y]^Y[y])&~C; // needs extension to degree 3-wt(y)
        int r=3-wt(y);
        if(!v)continue;
        if(r<0){good=0;break;}
        // puncture inverse: affine moments determine extension up to C,
        // and one of them has degree <=3.
        int a=0;
        for(int j=0;j<6;j++)if(par(v&F[1<<j]))a|=1<<j,v|=bit(1<<j);
        if(wt(v)%2)v|=1;
        T d=anf(v);
        if(d&b4){v^=C;d=anf(v);}
        if((d&b4)||(r<3&&(d&b3))||(r<2&&(d&b2))||(r==0&&(d&C&~T(1)))){good=0;break;}
        U[y]^=v;
     }
     if(!good)continue;
     ns++;
     anfy(U);
     int cp=0;
     for(int y=0;y<16;y++){
       PI[y]=U[y]^(D[y]&C)^C; // D=A+K+phiQ+P, pi=pi'+P*(D+P)
       assert(!((PI[y]^vals[y])&~C));
       cp+=wt(PI[y]&C);
     }
     if(3*cost+cp>114)continue;
     nsol++;
     for(T d:D)fo<<d<<" ";
     for(T d:PI)fo<<d<<" ";
     fo<<"\n";
   }
 }
}
vector<pair<int,T>> av[16];
int rest[17];
void choose(int i,int cost){
  if(i==16){finish(cost);return;}
  for(auto [a,val]:av[i]){
    if(cost+a+rest[i+1]>34)break;
    vals[i]=val;choose(i+1,cost+a);
  }
}
void assigned(){
 nr++;
 for(int y=15;y>=0;y--){
    T b=base[y] ^ anf(dt[y]);
    av[y].clear();
    for(int a=0;a<128;a++){
      T c=(b^F[a])&~C;
      int w=wt(c);
      if(w+rest[y+1]<=34)av[y].push_back({w,c});
    }
    if(av[y].empty())return;
    sort(av[y].begin(),av[y].end());
    rest[y]=av[y][0].first+rest[y+1];
 }
 choose(0,0);
}
struct Set{
 int n,mask[4],pos[4];
};
vector<Set> sets;
void prep(){
 for(int v=0;v<65536;v++){
  int n=wt(v);
  if(n>4)continue;
  Set s={};s.n=n;
  int j=0;
  for(int a=v;a;a&=a-1)s.pos[j++]=__builtin_ctz(a);
  bool ok=1;
  for(int i=0;i<n;i++){
    for(int k=1;k<32;k++){
       bool good=1;
       for(int j=0;j<n;j++)if(par(k&(16+s.pos[j]))!=(i==j))good=0;
       if(good){s.mask[i]=k;break;}
    }
    if(!s.mask[i])ok=0;
  }
  if(ok)sets.push_back(s);
 }
}
void solve(int n){
 nm++;
 for(int i=1;i<16;i++)m[i]=m[i&(i-1)]^m[i&-i];
 T req[32]={};req[16]=anf(G[g]);
 for(int k=1;k<16;k*=2)req[k]=pol[p][m[15^k]];
 // baseline contributes nothing to parity or first moments
 for(int i=1;i<32;i++)if(i&(i-1))req[i]=req[i&(i-1)]^req[i&-i];
 for(auto &s:sets)if(s.n<=n){
   T u[5]={};bool ok=1;
   for(int j=0;j<s.n;j++){
     int y=s.pos[j];T v=req[s.mask[j]];
     if(!v || (H && !(H>>y&1))){ok=0;break;}
     for(int x=y|16;x;x&=x-1)u[__builtin_ctz(x)]^=v;
   }
   if(!ok)continue;
   for(int k=0;k<5;k++)if(req[1<<k]!=u[k])ok=0;
   if(!ok)continue;
   for(int j=0;j<s.n;j++)dt[s.pos[j]]=req[s.mask[j]];
   for(int y=0;y<16;y++)R[y]=bwt[y]^dt[y];
   assigned();
   for(int j=0;j<s.n;j++)dt[s.pos[j]]=0;
 }
}
// Orbit signature under S8 on C and S5 on y.
int signature(int a,int b,bool e){
  int best=INT_MAX;
  for(int u=0;u<4;u++){
    int key=0;
    for(int j=0;j<(e?8:5);j++){
      int k=e?(j==0?0:j==7?63:1<<(j-1)):(1<<j);
      key+=1<<(4*((par(a&k)+2*par(b&k))^u));
    }
    best=min(best,key);
  }
  return best;
}
void gzero(){
 set<pair<int,int>> used;
 for(int k:{0,1,7}){
    p=k;
    for(int v=0;v<64;v++)if(!k||v<(v^p))
     for(int mask=v?1:0;mask<(v?16:1);mask++)
      for(int d=0;d<(p?16:1);d++){
       if(!used.insert({signature(v,k,true),signature(mask,d,false)}).second)continue;
       for(int i=1;i<16;i*=2)m[i]=((mask&i)?v:0)^((d&i)?p:0);
       solve(3);
      }
 }
}
void cases(vector<int>&ker,int k,int step){
 if(step==4){
   solve(H?4:3);
   return;
 }
 for(int v:ker){
    m[1<<step]=v^((k>>step&1)?basis[0]:0);
    cases(ker,k,step+1);
 }
}
void enumerate(){
  for(g=0;g<32768;g++)if(orb[g]==g){
    auto &rows=table[anf(Gam[g])];
    int best=6,bc=0;Row E;
    for(auto &r:rows)if(r.w<best)best=r.w,E=r;
    if(best>2)continue;
    for(auto &r:rows)if(r.w==best)bc++;
    // verify punctured distance
    int mu=56;
    for(int i=0;i<128;i++)mu=min(mu,wt((G[g]^F[i])&~C));
    if(best==2){assert(bc<=2 && mu>10);continue;}
    assert(bc==1);
    H=0;
    for(int i=0;i<16;i++)base[i]=E.v,bwt[i]=E.d;
    if(g==0)gzero();
    else{
     map<T,vector<int>> classes;
     for(int i=0;i<64;i++)classes[anf(F[i]&G[g])&b3].push_back(i);
     for(int v:classes[0]){
        p=v;cases(classes[0],0,0);
     }
     if(best==0)assert((anf(Gam[g])==b4) || Gam[g]==0);
     if(best==1)assert(mu>=16&&classes[0].size()==1);
     else{
       for(auto &[shift,cs]:classes)if(shift){
          int best2=6;Row E2;
          for(auto &r:rows)if(r.c==(E.c^shift)&&r.w<best2)E2=r,best2=r.w;
          if(best2>5)continue;
          assert(best2>=4);
          basis[0]=cs[0];
          set<pair<int,int>> seen;
          for(int h=0;h<32;h++){
            if(!seen.insert({signature(h&15,0,false),h>>4}).second)continue;
            H=qpat;
            for(int i=0;i<16;i++)H^=par((i|16)&h)<<i;
            if(wt(H)!=6)continue;
            for(int i=0;i<16;i++)if(H>>i&1)base[i]=E2.v,bwt[i]=E2.d;else base[i]=E.v,bwt[i]=E.d;
            for(int j:cs){p=j;cases(classes[0],h,0);}
          }
       }
     }
    }
    cout<<g<<" best "<<best<<" nm "<<nm<<" nr "<<nr<<" E "<<nE<<" k "<<nk<<" S "<<ns<<" final "<<nsol<<endl;
  }
}
int main(int argc,char**argv){
 assert(argc==2);fo.open(argv[1]);assert(fo.good());
 init();setup();prep();row(0,0,0,0);
 enumerate();
}
