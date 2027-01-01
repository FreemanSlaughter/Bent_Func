// Exact enumeration in close544.md. Write D, pi as sixteen 64-bit words each.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int T[64],W[15],index1[64],bmap[6];
U G[32768],Gam[32768],A,Q,F[128];
int pors[32768];
int par(U x){return __builtin_parityll(x);}
U bit(int x){return U(1)<<x;}
int wt(U x){return __builtin_popcountll(x);}
void init(){
 int j=0;
 for(int x=0;x<64;x++)if(wt(x)==2)W[j]=x,index1[x]=j++;
 for(int x=0;x<64;x++){
  if(wt(x)==0||wt(x)>=5)A|=bit(x);
  if(((wt(x)+1)/2)%2)Q|=bit(x);
  for(int f=0;f<128;f++)if(par(x&f)^(f>>6))F[f]|=bit(x);
  for(int i=0;i<15;i++)if((W[i]&x)==W[i]) T[x]|=1<<i;
 }
 for(int p=0;p<32768;p++){
  int s=0;
  for(int i=0;i<15;i++)if((p>>i)&1){
   for(int j=0;j<i;j++)if((p>>j&1)&&!(W[i]&W[j]))s^=1<<index1[63^W[i]^W[j]];
  }

  for(int x=0;x<64;x++){
   if(par(T[x]&p))G[p]|=bit(x);
   for(int j=0;j<15;j++)if((s>>j&1) && (x|W[j])==63) Gam[p]^=bit(x);
  }
 }
 // Orbits of polars under permutations of the even seven-set.
 for(int p=0;p<32768;p++)pors[p]=-1;
 for(int p=0;p<32768;p++)if(pors[p]<0){
  queue<int> q;q.push(p);pors[p]=p;
  while(q.size()){
   int a=q.front();q.pop();
   for(int j=0;j<6;j++){
    for(int i=0;i<6;i++){
     int x=(1<<i)+64;
     int k=((x>>j)^(x>>(j+1)))&1;
     bmap[i]=(x^(k*3<<j))&63;
    }
    int b=0;
    for(int x=0;x<15;x++){
     int i=__builtin_ctz(W[x]),k=__builtin_ctz(W[x]^(1<<i));
     b|=par(a&(T[bmap[i]]^T[bmap[k]]^T[bmap[i]^bmap[k]]))<<x;
    }
    if(pors[b]<0)pors[b]=p,q.push(b);
   }
  }
 }
}
// Distance from quadratic words on six bits, using two five-bit slices.
using B=uint32_t;
unsigned char D[1<<26];
int idx[32]; B B0[64];
int synd(B f){
 for(int i=0;i<5;i++)f^=(f&~B0[1<<i])<<(1<<i);
 int s=0;
 for(int i=0;i<32;i++)if(wt(i)>=2)s|=((f>>i)&1)<<idx[i];
 return s;
}
void build(){
 int n=0;
 for(int i=0;i<32;i++)if(wt(i)==2)idx[i]=n++;
 for(int i=0;i<32;i++)if(wt(i)>2)idx[i]=n++;
 for(int i=0;i<32;i++)for(int j=0;j<32;j++)if((i&j)==i)B0[i]|=1u<<j;
 B basis[26];for(int j=0;j<32;j++)if(wt(j)>=2)basis[idx[j]]=B0[j];
 static B RM[64];
 for(int i=0;i<64;i++)RM[i]=F[i&31]^((i>>5)?~0u:0);
 B x=0;
 for(int i=0;i<(1<<26);i++){
  if(i)x^=basis[__builtin_ctz(i)];
  int m=32;
  for(int j=0;j<64;j++)m=min(m,__builtin_popcount(RM[j]^x));
  D[i^(i>>1)]=m;
 }
}
int dist(U f){
 int l=synd(f),r=synd(f>>32),s=64;
 for(int j=0;j<1024;j++)s=min(s,D[l^j]+D[r^j]);
 return s;
}
int p,k,h[128][2],w[128];
int step1,step2,step3;
U e;
ofstream fil;
int b[16],q;

U mon[64],YY[16],D1[16];
// Recover all cubic correction terms involving y by majority on flats
// disjoint from the exceptional label 0.
void decode(int mask,int ee){
 int count=0,n=0;
 for(int i=1;i<16;i++)if(!(ee&i)){
   U x=0;
   for(int j=ee;;j=(j-1)&ee){x^=YY[i|j];if(!j)break;}
   for(int j=mask;j;j&=j-1)x^=x<<(j&-j);
   count+=wt(x&mon[mask]);n+=wt(mon[mask]);
 }
 if(2*count>n)for(int i=0;i<16;i++)if((i&ee)==ee)YY[i]^=mon[mask];
}

void check(){
 int np=0;
 U W[16];
 for(int i=0;i<16;i++){
   U f=(b[i]>>6)?~0ull:0,P=i?0:~0ull;
   U v=G[p]^F[b[i]&63]^((q>>i&1)?~0ull:0);
   U K=v^(f&Q)^P;
   W[i]=v;
   D1[i]=A^K;
   YY[i]=((A^v)&P)^((A^Q)&v)^(f&(A^(Q&(A^v^P))));
 }
 // Mobius to recover quadratic part
 for(int j=1;j<16;j*=2)for(int i=0;i<16;i++)if(i&j)W[i]^=W[i^j];
 int m[50];
 for(int i=0;i<16;i++){
  U a=W[i];
  for(int j=1;j<64;j*=2)a^=(a<<j)&mon[j];
  while(a){
    int x=__builtin_ctzll(a)+64*i;
    assert(wt(x)<=2);
    if(wt(x)==2)m[np++]=x;
    a&=a-1;
  }
 }
 U C[16]={};
 for(int i=0;i<np;i++)for(int j=0;j<i;j++)if(!(m[i]&m[j])){
  int v=m[i]|m[j];
  C[v>>6]^=mon[v&63];
 }
 for(int j=1;j<16;j*=2)for(int i=0;i<16;i++)if(i&j)C[i]^=C[i^j];
 for(int i=0;i<16;i++)YY[i]^=C[i];
 for(int j=3;j>=1;j--)for(int m=1;m<1024;m++)if((m&63)&&wt(m)==j)decode(m&63,m>>6);
 // A cubic on four bits can prescribe the fifteen nonzero labels freely.
 int a=0,x=0;
 for(int i=1;i<16;i++){
   int r=wt(YY[i]);
   if(r>32){YY[i]^=~0ull;YY[0]^=~0ull;r=64-r;}
   a+=r;if(r>=31)x=i;
 }
 if(a>33)return;
 auto record=[&](int a){
   int s=wt(YY[0]);if(3*a+s>100)return;
   step3++;
   for(U v:D1)fil<<" "<<v;
   for(U v:YY)fil<<" "<<v;
   fil<<"\n";
 };
 record(a);
 if(x&&a+64-2*wt(YY[x])<=33){
   a+=64-2*wt(YY[x]);
   YY[x]^=~0ull;YY[0]^=~0ull;
   record(a);
 }
}
// Enumerate the affine image of (y slope, phi) and quadratic label constants.
vector<int>u{0},constants;
void near(int depth){
 for(int j:u){
  for(int i=0;i<16;i++)b[i]=u[i%u.size()]^j^(k%64);
  for(auto qc:constants){
   q=qc;
   int s=0;
   for(int i=1;i<16&&s<34;i++)s+=h[b[i]][(q>>i)&1];
   int v=h[b[0]][1^(q&1)];
   if(s>33||s*3+v>100||s+v>76)continue;
   step2++;check();
  }
 }
}
void rec(int depth,int last){
 int sum=0,m=0;
 for(int i:u)sum+=w[i],m=max(m,w[i]);
 if(sum-m>33)return;
 if(sum*(16>>depth)-m<=33)near(depth);
 if(depth==4)return;
 for(int j=last+1;j<128;j++){
  bool ok=true;
  for(int i:u)if((i^j)<j){ok=false;break;}
  if(!ok)continue;
  int t=u.size();
  for(int i=0;i<t;i++)u.push_back(u[i]^j);
  rec(depth+1,j);
  u.resize(t);
 }
}

// Test all possible words of weight <=2 for one section off P.
// Its syndrome modulo cubics uniquely determines the affine part for fixed p.
U reduce3(U x){
 for(int j=1;j<64;j*=2)x^=(x<<j)&mon[j];
 static U high=0;
 if(!high)for(int i=0;i<64;i++)if(wt(i)>3)high|=bit(i);
 return x&high;
}
void test(){
 step1++;
 U c=e^((A^Q)&(G[p]^F[k]))^Gam[p]^(G[p]&F[k]);
 for(int j=0;j<2;j++)for(int l=0;l<128;l++){
   U g=G[p]^(j?Q:0);
   U gm=Gam[p]^(j?(A^(Q&G[p])):0);
   U v=c^((A^Q)&(g^F[l]))^gm^(g&F[l]);
   h[64*j+l%64][l/64]=dist(v);
 }
 assert(h[k%64][k/64]==wt(e));
 for(int i=0;i<128;i++)w[i]=min(h[i^(k%64)][0],h[i^(k%64)][1]);
 rec(0,0);
}
void anchor(int i,int n,U x){
 U r=reduce3(x);
 for(int g=0;g<32768;g++)if(pors[g]==g){
   for(int j=0;j<128;j++)if(reduce3(((A^Q)&(G[g]^F[j]))^Gam[g])==r){
     p=g;k=j;e=x;test();
   }
 }
 if(n)for(int j=i;j<64;j++)anchor(j+1,n-1,x|bit(j));
}
int main(int argc,char **argv){
 assert(argc==2);
 fil.open(argv[1]);assert(fil.good());
 init(); build();
 for(int j=0;j<64;j++)for(int i=0;i<64;i++)if((i&j)==j)mon[j]|=bit(i);
 constants.push_back(0);
 for(int i=0;i<16;i++)if(wt(i)<=2){
   int z=0;for(int j=0;j<16;j++)z|=((j&i)==i)<<j;
   int n=constants.size();for(int j=0;j<n;j++)constants.push_back(constants[j]^z);
 }
 int orbits=0;
 for(int i=0;i<32768;i++)orbits+=pors[i]==i;
 anchor(0,2,0);
 fil.close();assert(fil.good());
 cout<<"Polar orbits "<<orbits<<", initial sections "<<step1
     <<", distance filter "<<step2<<", decoded "<<step3<<endl;
 assert(orbits==54 && step3==576);
}
