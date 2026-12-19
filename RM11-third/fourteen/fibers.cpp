#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
int ch(int x){return (__builtin_popcount(x)&2)?-1:1;}
int v[16],h[16][16],p[16];
int z,cost[4][3]={{1,0,2},{1,1,0},{0,1,1},{2,0,1}};
int shape(int x){return !x?0:x<=10?1:2;}
int s(int i,int j){return ((i+j)&1)?-1:1;}
struct Row{int n[4],sz,weight,score;};
vector<Row> opt[16];Row R[16];long long stats[3][10];
int d,idx;
int mn[17][5];
int wt(int x){return !!(x&3)+!!(x&12)+!!(x&48);}
int valid[2][10][28][28];
int idxv[32],wm[16];
// Subset DP for the possible XORs at each (n0,n1,n2,n3).
void fillmap(){
 for(int i=0;i<16;i++)idxv[v[i]]=i;
 bool arr[2][10][28][28][64]={};
 arr[0][0][0][0][0]=1;
 for(int x=0;x<64;x++) {
  int w=wt(x);
  for(int b=1;b>=0;b--)for(int c=9;c>=0;c--)for(int e=27;e>=0;e--)for(int f=27;f>=0;f--){
   int r[]={b,c,e,f}; if(!r[w])continue; r[w]--;
   for(int i=0;i<64;i++)arr[b][c][e][f][i]|=arr[r[0]][r[1]][r[2]][r[3]][i^x];
  }
 }
 for(int b=0;b<=1;b++)for(int c=0;c<=9;c++)for(int e=0;e<=27;e++)for(int f=0;f<=27;f++)
  for(int i=0;i<64;i++)if(arr[b][c][e][f][i])valid[b][c][e][f]|=1<<wt(i);
}
using Word=unsigned long long;
Word masks[16];
int vs[32],ys[32];

int tensor(int u){
 int t=0;
 for(int i=0;i<6;i++)for(int j=0;j<i;j++)if(i/2!=j/2)t=2*t+((u>>i)&(u>>j)&1);
 return t;
}
int ts[64];
int qu[16];
struct Node{int xor6,T;Word s;};
Word sig[64],dm[27];
vector<Node> allsets[5][5];
vector<Node> C[10][5][5][64],F0[3];
vector<int> vals[4];vector<Node> *L[16];int nc, seqn[16],last[16],m[16];
// Three nine-entry tables, then eight cubic products.
Word getsig(int x){
 int a=x&3,b=(x>>2)&3,c=x>>4;
 auto pair=[](int u,int v){return u&&v?1ULL<<(3*u+v-4):0;};
 Word d=pair(a,b)|(pair(b,c)<<9)|(pair(a,c)<<18);
 for(int j=0;j<8;j++)if(a>>(j&1)&1U&&b>>(j>>1&1)&1U&&c>>(j>>2)&1U)d|=1ULL<<(27+j);
 return d;
}
// At every nonzero last coordinate, at most four rows with i >= 2
// will need to be tested. solve() checks this at runtime.
void gen(int a,int b,int aa,int bb,Node nd){
 if(a+b<=4){
   allsets[a][b].push_back(nd);
   if(!a&&b<3)F0[b].push_back(nd);
 }
 if(a+b==4)return;
 for(int k=b?3:2;k<=3;k++)for(int t=k==2?aa:bb;t<27;t++){
   int x=vals[k][t];
   gen(a+(k==2),b+(k==3),k==2?t+1:aa,k==3?t+1:bb,{nd.xor6^x,nd.T^ts[x],nd.s^sig[x]});
 }
}
// At v=0 the pair tables determine all weight-two rows up to three bits.
bool endcheck(Word st){
 int *u=R[0].n;
 assert(u[3]<=2);
 for(auto f:F0[u[3]]){
  Word sig2=st^f.s;
  if(sig2>>27)continue;
  for(int h=0;h<8;h++){
    int e=sig2;
    for(int j=0;j<3;j++)if(h>>j&1)e^=511<<(9*j);
    if(__builtin_popcount(e)!=u[2])continue;
    int w=m[0]^f.xor6;
    for(int t=e;t;t&=t-1){
      int x=dm[__builtin_ctz(t)];w^=x;
    }
    if(!(valid[0][u[1]][0][0]>>wt(w)&1))continue;
    return true;
  }
 }
 return false;
}
// The variable last[i] picks a functional killing every later fiber.
bool resolve(int i,Word st,int* sums){
 if(i==nc)return endcheck(st);
 int a=seqn[i],w=v[a],t=0;
 for(int b=last[i];b;b&=b-1)t^=sums[__builtin_ctz(b)];
 for(const auto&nd:*L[a]){
   if(last[i]&&nd.T!=t)continue;
   for(int b=w;b;b&=b-1)sums[__builtin_ctz(b)]^=nd.T;

   if(resolve(i+1,st^nd.s,sums))return true;
   for(int b=w;b;b&=b-1)sums[__builtin_ctz(b)]^=nd.T;
 }
 return false;
}
bool solve(){
 // Sort columns, and use the decreasing order 3,2,1 for the first appearances of block labels.
 Word prev=~0ULL;
 for(int k=0;k<3;k++){
   int seen[4]={},top=3;
   Word col=0;
   for(int j=0;j<16;j++){
     int w=(ys[j]>>(2*k))&3;
     if(w&&!seen[w]){if(w!=top)return false;seen[w]=1;top--;}
     col=4*col+w;
   }
   if(col>prev)return false;
   prev=col;
 }
 stats[idx][5]++;
 nc=0;
 for(int a=1;a<16;a++){
  auto&u=R[a].n;

  if(!u[2]&&!u[3])continue;
  assert(u[2]+u[3]<=4);
  L[a]=&C[u[1]][u[2]][u[3]][m[a]];
  if(L[a]->empty()){
    for(auto &nd:allsets[u[2]][u[3]])
      if(valid[0][u[1]][0][0]>>wt(m[a]^nd.xor6)&1)L[a]->push_back(nd);
  }
  seqn[nc++]=a;
 }
 sort(seqn,seqn+nc,[](int a,int b){return L[a]->size()<L[b]->size();});
 int basis[5]={},sums[5]={};
 for(int i=nc-1;i>=0;i--){
  int r=v[seqn[i]];last[i]=0;
  for(int b=0;b<5;b++)if(r>>b&1){
    if(!basis[b]){
     basis[b]=r;
     int best=1<<b;
     for(int c=b-1;c>=0;c--)if(__builtin_parity(best&basis[c]))best|=1<<c;
     last[i]=best;break;
    }
    r^=basis[b];
  }
 }
 return resolve(0,0,sums);
}

bool checkmom(){
 int sums[5]={};
 for(int i=0;i<16;i++){
   int a=vs[i];m[a]=ys[i];if(!qu[a])continue;
   for(int j=0;j<5;j++)if(qu[a]>>j&1)sums[j]^=ts[ys[i]];
 }
 for(int s:sums)if(s)return false;
 return solve();
}
// Reduce modulo the span of fibers whose cross products are unknown.
void prepare(){
 int unknown[5]={};
 for(int a=1;a<16;a++){
  auto&r=R[a];
  if(r.n[2]+r.n[3]&&(r.n[2]+r.n[3]>1||r.n[1])){
   int w=v[a];for(int i=0;i<5;i++)if(w>>i&1){if(!unknown[i]){unknown[i]=w;break;}w^=unknown[i];}
  }
 }
 for(int a=0;a<16;a++){
    int w=R[a].n[2]+R[a].n[3]?v[a]:0;
    for(int i=0;i<5;i++)if(w>>i&1)w^=unknown[i];
    qu[a]=w;
 }
}

// Extend the binary sum map from an affine subspace to its double.
bool affine(int sz,int fixed){
 if(sz==16)return checkmom();
 int a=-1,lo=65;
 for(int i=0;i<16;i++)if(!(fixed>>i&1)){
  int q=__builtin_popcountll(masks[wm[i]]);
  if(q<lo){lo=q;a=i;}
 }
 int newfix=fixed;
 for(int j=0;j<sz;j++){vs[sz+j]=idxv[v[vs[j]]^v[vs[0]]^v[a]];newfix|=1<<vs[sz+j];}
 if(!sz){vs[0]=a;newfix=1<<a;}
 Word poss=masks[wm[a]];
 for(int y=0;y<(sz?64:4);y++){
   int w=sz?y:(1<<(2*y))-1;
   if(!(poss>>w&1))continue;
   if(!sz){ys[0]=w;if(affine(1,newfix))return true;continue;}
   bool ok=true;
   for(int j=0;j<sz;j++){
     int q=ys[j]^ys[0]^w;
     ys[sz+j]=q;
     if(!(masks[wm[vs[sz+j]]]>>q&1)){ok=false;break;}
   }
   if(ok&&affine(2*sz,newfix))return true;
 }
 return false;
}

// Verify the two families of cuts and the aggregated Z bounds.
void check(){
 auto &st=stats[idx];
 st[0]++;
 
 for(int x=1;x<16;x++){
  int k=0;bool exception=false;
  for(int a=0;a<16;a++) if(__builtin_parity(v[x]&v[a])){
    k+=R[a].sz;
    if(a>=11&&R[a].n[0])exception=true;
  }
  if(k<8||k>24||(x<=10&&k==8&&!exception))return;
 }
 st[1]++;
 int neg=0,fp=0;
 int W[4][16]={};
 for(int a=0;a<16;a++){
    for(int i=0;i<4;i++){
      int t=s(i,shape(a))*R[a].n[i];
      W[0][a]+=t;
      W[1][a]+=t*(4*i-9);
      W[2][a]+=t*((4*i-9)*(4*i-9)-(27-8*i))/2;
      W[3][a]+=t*(i==0?-27:i==1?9:i==2?-3:1);
    }
 }
 int N[4]={1,9,27,27};
 for(int t=0;t<4;t++) for(int x=0;x<16;x++){
    int q=inner_product(h[x],h[x]+16,W[t],0),n=N[t];
    if((t==0&&x>=11)||(t==1&&!x))continue;
    if(q< -18*n||(q-6*n)%8)return;
    if(q>6*n)fp+=(q-6*n+15)/16;
    if(q< -10*n)neg+=(-10*n-q)/8;
 }
 if(fp>1||neg>9)return;
 st[2]++;
 int active=0;
 for(int a=0;a<16;a++)for(int i=1;i<4;i++)active+=R[a].n[i]*i;
 if(2*active<90-4*R[0].n[1])return;
 st[3]++;
 for(int a=0;a<16;a++){auto &u=R[a].n;wm[a]=valid[u[0]][u[1]][u[2]][u[3]];}
 prepare();if(!affine(0,0))return;
 st[4]++;
 if(st[4]<=2){
   cerr<<"Z "<<z<<" active "<<active<<endl;
   for(int i=0;i<4;i++){for(auto&r:R)cerr<<r.n[i]<<" ";cerr<<endl;}
 }
}
void rec(int a,int n,int e,int score){
 if(n<mn[a][e])return;
 if(a==16){if(n==0&&e==0&&score==0)check();return;}
 for(auto&r:opt[a])if(r.weight<=e&&r.sz<=n){R[a]=r;rec(a+1,n-r.sz,e-r.weight,score-r.score);}
}
// For the current P compute all shape counts, with a suffix minimum size mn.
void analyze(){
   z=accumulate(p,p+16,0); d=(-2-z)/4; idx=d/2;
   for(int a=15;a>=0;a--){
     opt[a].clear();
     int j=shape(a);
     for(int c=0;c<=d;c++)mn[a][c]=100;
     for(int b=0;b<=1;b++)for(int c=0;c<=9;c++)for(int e=0;e<=27;e++){
       int f=b-c+e-p[a]*s(0,j);
       int n=b+c+e+f;
       if(f<0||f>27||n>32)continue;
       Row r={{b,c,e,f},n,0,0};
       for(int i=0;i<4;i++){r.weight+=cost[i][j]*r.n[i];r.score+=s(i,j)*r.n[i]*(4*i-9);}
       if(r.weight>d)continue;
       opt[a].push_back(r);
       for(int w=r.weight;w<=d;w++)mn[a][w]=min(mn[a][w],n+mn[a+1][w-r.weight]);
     }
   }
   stats[idx][6]++;
   rec(0,32,d,126);
 }

// Invert the sixteen values on the last summand and quotient by S_5.
set<array<int,16>> seen;
int values[16];
void project(int j, bool available){
 if(j<11){
  for(int t:{-18,-10,-2,6,22})if(t!=22||available){
    values[j]=t;
    project(j+1,available&&t!=22);
  }
  return;
 }
 int mass=0;
 for(int a=0;a<16;a++){
   int val=0;
   for(int x=0;x<16;x++)val+=h[x][a]*values[x];
   if(val%16)return;
   p[a]=val/16;
   if(a&&((p[0]^p[a]^(a<11))&1))return;
   mass+=abs(p[a]);
   if(mass>32)return;
 }
 array<int,16> permuted;
 copy(p,p+16,permuted.begin());
 if(seen.count(permuted))return;
 int perm[]={0,1,2,3,4};
 do{
  for(int i=0;i<16;i++){
   int w=0;
   for(int k=0;k<5;k++)if(v[i]>>k&1)w|=1<<perm[k];
   permuted[i]=p[idxv[w]];
  }
  seen.insert(permuted);
 }while(next_permutation(perm,perm+5));
 analyze();
}
int main(){
 int k=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)v[++k]=(1<<i)+(1<<j);
 for(int i=0;i<5;i++){v[++k]=31^(1<<i);values[k]=14;}
 for(int i=0;i<16;i++)for(int j=0;j<16;j++)h[i][j]=ch(v[j])*ch(v[i]^v[j]);
 fillmap();
 for(int i=0;i<16;i++)for(int j=0;j<64;j++)if(i>>wt(j)&1)masks[i]|=1ULL<<j;
 for(int x=0;x<64;x++){
  ts[x]=tensor(x);
  sig[x]=getsig(x);
  vals[wt(x)].push_back(x);
  if(wt(x)==2)dm[__builtin_ctz(sig[x])]=x;
 }
 gen(0,0,0,0,{});
 for(int t:{-2,-10,-18}){
   values[0]=t;
   project(1,true);
 }
 cout<<"signed margins before symmetry "<<seen.size()<<"\n";
 cout<<"Z0  margins  profiles  quint-cuts  shift-sums  triple-cuts  affine  survivors\n";
 for(int i=0;i<3;i++){
   cout<<(-2-8*i);
   for(int j:{6,0,1,2,3,5,4})cout<<" "<<stats[i][j];
   cout<<endl;
   if(stats[i][4])return 1;
 }
}
