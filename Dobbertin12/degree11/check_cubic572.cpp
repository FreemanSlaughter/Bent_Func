// Extend check_switch_high.cpp to the cutoff 23 and the budget at 572.
#define main skip
#include "check_cells532.cpp"
#undef main
using namespace std;
uint64_t map6[32768],lin6[64];
void init6(){
 for(int i=0;i<64;i++){
  uint64_t mask=1ULL<<i;
  for(int j=0;j<64;j++)if(__builtin_parity(i&j))lin6[j]|=mask;
  int p=0;for(int j=1;j<6;j++)for(int k=0;k<j;k++)if(((i>>j)&(i>>k))&1)p|=1<<id(j,k);
  for(int j=0;j<32768;j++)if(__builtin_parity(p&j))map6[j]|=mask;
 }
}
vector<int> orb(int v){
 vector<int> reps; vector<char> used(1<<21);vector<array<int,7>> acts;
 for(int i=1;i<10;i++)for(int j=0;j<i;j++){
  int z=0;for(int m=0;m<8;m++)if(Y[v][push(1<<m,i,j)])z|=1<<m;
  if(z!=v)continue;
  array<int,7> rows;
  for(int k=0;k<7;k++)rows[k]=push((2<<k)|Y[v][2<<k],i,j)>>1;
  acts.push_back(rows);
 }
 for(int g=1;g<1<<21;g++){
  if(used[g])continue;
  int basis[7]={},rank=0;
  for(int i=0;i<7;i++){
   int r=0;for(int j=0;j<7;j++)if(i!=j&&edge(g,i,j))r|=1<<j;
   while(r){
    int b=__builtin_ctz(r);if(!basis[b]){basis[b]=r;rank++;break;}r^=basis[b];
   }
  }
  if(rank!=2)continue;
  reps.push_back(g);
  vector<int> T={g};used[g]=1;
  for(int i=0;i<int(T.size());i++){
   int h=T[i],M[7]={};
   for(int j=1;j<7;j++)for(int k=0;k<j;k++)if(edge(h,j,k)){M[j]|=1<<k;M[k]|=1<<j;}
   for(auto& a:acts){
    int w=0;
    for(int j=1;j<7;j++){
     int r=0;for(int t=a[j];t;t&=t-1)r^=M[__builtin_ctz(t)];
     for(int k=0;k<j;k++)w|=__builtin_parity(r&a[k])<<id(j,k);
    }
    if(!used[w]){used[w]=1;T.push_back(w);}
   }
  }
 }
 return reps;
}
int solve(b f,b q,int limit,bool exact=false){
 using U=uint64_t;
 int z=limit+1,nrec=0;
 auto lo=[&](b s){return (s&b((U)-1)).to_ullong();};
 U val[4],mask[4];
 for(int i=0;i<4;i++){val[i]=lo(f>>(64*i));mask[i]=lo(q>>(64*i));}
 for(int gg=0;gg<32768;gg++){ U X=map6[gg];
  int m[4],Y[4][64],sum=0,signs[4][64];
  for(int i=0;i<4;i++) {
   int n=__builtin_popcountll(mask[i]);m[i]=128;
   for(int k=0;k<64;k++){
    int r=__builtin_popcountll((X^val[i]^lin6[k])&mask[i]);signs[i][k]=r;Y[i][k]=min(r,n-r);m[i]=min(m[i],Y[i][k]);
   }
   sum+=m[i];
   if(sum>=z)break;
  }
  if(sum>=z)continue;
  for(int i=0;i<64;i++)if(Y[0][i]-m[0]+sum<z)
   for(int j=0;j<64;j++)if(Y[0][i]+Y[1][j]+m[2]+m[3]<z)
    for(int k=0;k<64;k++)if(Y[0][i]+Y[1][j]+Y[2][k]+Y[3][i^j^k]<z){
      int bs[4]={i,j,k,i^j^k};
      for(int sg=0;sg<16;sg++){
       int val=0;for(int r=0;r<4;r++){
        int a=signs[r][bs[r]];
        val+=sg>>r&1?__builtin_popcountll(mask[r])-a:a;
       }
       if(val<z){
         if(exact){
           assert((gg==0&&!(i|j|k|sg))||(gg==32767&&i==63&&!(j|k)&&sg==14));
           nrec++;
         }else z=val;
       }
      }
    }
 }
 if(exact)assert(nrec==2);
 return z;
}

int main(){
 init();init6();Q^=Y[255];
 for(int v:{1,7}){
   auto h=orb(v);
   int m=0;
   for(auto g:h){
    b t;for(int i=1;i<7;i++)for(int j=0;j<i;j++)if(edge(g,i,j))t^=Y[v]&X[(2<<i)|(2<<j)];
    int a=solve(A^t,~Q,15),d=solve(A^t,Q,19);
    assert((a>=16&&d>=12)||(a==10&&d>=20&&g==1));
    if(a==10){m++;assert(t==X[7]);}
   }
   cout<<"slope "<<v<<" orbits "<<h.size()<<" with minimum 10: "<<m<<endl;
   assert(m==1);
 }
 solve(A^X[7],~Q,23,true);
 int margin=100000000;
 for(int v:{1,7})for(int off=1;off<16;off+=1)if(__builtin_parity(off))for(int a=0;a<8;a++){
   if(__builtin_parity(v&a)!=(off>>3))continue;
   int W[1024],n=0,p=0,c=0,I=0,j=0;
   for(int x=0;x<1024;x++){
    int y=x&255,L=x>>8==3,M=Y[v][y]^((off>>(x>>8))&1);
    int R=Q[y],q=M^R,K=A[y]^X[7][y],D=L&&((y&7)==a);
    n+=q;p+=q*(1-M);c+=K*(1-R);
    I+=D*(1-R);j+=D*K*(1-R);
    W[x]=q*(1-M)*(1-2*(K^L^D));
   }
   if(n!=528)continue;
   for(int k=1;k<1024;k<<=1)for(int x=0;x<1024;x++)if(!(x&k)){
      int a=W[x],b=W[x+k];W[x]=a+b;W[x+k]=a-b;
   }
   int delta=64*p;
   for(int x:W)delta-=4*max(0,abs(x)-16);
   int cost=224*(c-j)+192*32+32*(I-j)+192*39+delta;
   margin=min(margin,cost-25152);
 }
 assert(margin>0);
 cout<<"minimum excess "<<margin<<endl;
}
