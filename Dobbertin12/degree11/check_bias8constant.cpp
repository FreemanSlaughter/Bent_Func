// Biased J8, weight 256 of T+M with W=0. Graph routine adapted from check_biascells.cpp.
// Compile with g++ -std=c++17 -O3 -march=native, assertions enabled.
#include <bits/stdc++.h>
using namespace std;

int wt(int x){return __builtin_popcount(x);}
int id(int i,int j){return i*(i-1)/2+j;} // i>j
int edge(int g,int i,int j){return g>>id(max(i,j),min(i,j))&1;}

// Smallest adjacency mask among orders with nondecreasing degree.
int canon(int a,int n){
  int d[8]={};
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(edge(a,i,j)){d[i]++;d[j]++;}
  int s[8];
  copy(d,d+n,s);
  for(int i=1;i<n;i++)for(int j=i;j>0&&s[j-1]>s[j];j--)swap(s[j],s[j-1]);
  int v[8],best=INT_MAX;
  auto visit=[&](auto&& visit,int i,int used,int g)->void{
    if(g>=best)return;
    if(i==n){best=g;return;}
    for(int b=0;b<n;b++)if(!(used>>b&1)&&s[i]==d[b]){
      int h=g;
      for(int j=0;j<i;j++)h|=edge(a,b,v[j])<<id(i,j);
      v[i]=b;
      visit(visit,i+1,used|(1<<b),h);
    }
  };
  visit(visit,0,0,0);
  return best;
}

set<int> graphs(){
  set<int> reps={0};
  for(int n=2;n<=8;n++){
    set<int> next;
    for(int b:reps)for(int c=0;c<1<<(n-1);c++)
      next.insert(canon(b|(c<<id(n-1,0)),n));
    swap(reps,next);
  }
  assert(reps.size()==12346);
  return reps;
}

void transform(int *v){
  for(int i=1;i<256;i*=2)for(int j=0;j<256;j+=2*i)for(int k=0;k<i;k++){
    int x=v[j+k],y=v[j+k+i];
    v[j+k]=x+y;
    v[j+k+i]=x-y;
  }
}

int parity(int i){return __builtin_parity(i);}

// All comparisons of optimized masks use units of four and round down.
// Only the score is used. The mask need not be optimal.
long marked[4],plain[4][2],both[4][2];
int gaps[4][4];
int rankgram(int f[256],int s,int slope){
 int rows[9]={};
 for(int x=0;x<256;x++){
  int k=wt(x),b=(k<=2||k>=7),L=(k>>1)&1;
  if(L==s)continue;
  int S=L-2*b;if(k==1||k==8)S=2;
  int H=f[x]+parity(x&slope)+(slope>>8);
  int A=b^(H&1);
  int pi=(1-(1-2*s)*(1-2*S)+4*H-2*(1-2*A))/8;
  if(pi&1){int v=x|256;for(int j=v;j;j&=j-1)rows[__builtin_ctz(j)]^=v;}
 }
 int rk=0;
 for(int i=0;i<9;i++)if(rows[i]){
  ++rk;int a=rows[i]&-rows[i];
  for(int j=i+1;j<9;j++)if(rows[j]&a)rows[j]^=rows[i];
 }
 return rk;
}

using vi=array<int,1024>;
void wht(vi& v){
 for(int i=1;i<1024;i*=2)for(int j=0;j<1024;j+=2*i)for(int k=0;k<i;k++){
  int x=v[j+k],y=v[j+k+i];v[j+k]=x+y;v[j+k+i]=x-y;
 }
}
int opt(int F[256],int a,int b,int h,int f,int g,int lim){
 vi S,W,A,B;
 for(int j=0;j<1024;j++){
  int x=j&255,y=j>>8,L=(wt(x)>>1)&1,k=wt(x)<=2||wt(x)>=7;
  int m=y==0?a:b;
  int r=y==0?h:y==1?f:g;
  S[j]=(y!=3&&(L^m))*(1-2*(k^(F[x]&1)^parity(r&x))); W[j]=S[j]*1024;
 }
 int best=INT_MIN;
 for(int p=0;p<100;p++){
   A=W;wht(A);
   int gain=0,sm=max(512,10240/(1+p/10));
   for(int j=0;j<1024;j++){
    gain+=36*abs(W[j])-abs(A[j]);
    B[j]=clamp(1024*A[j]/sm,-1024,1024);
   }
   best=max(best,max(0,gain)/1024);
   if(best>lim)return best;
   wht(B);
   for(int j=0;j<1024;j++){
    int z=S[j];if(!z)continue;
    W[j]=z*clamp(z*W[j]+int((36LL*1024-B[j]*z)*sm/(1024*1024)),0,1024);
   }
 }
 return best;
}

int even(int F[256],int s,int d0,int low,int lastmask,int dbit,int nonzero,int rounds){
 vi t,zl,zh,xl,xh,lo,hi,mid,A,B,C,D;

 for(int j=0;j<1024;j++){
  int x=j&255,y=j>>8,L=(wt(x)>>1)&1,b=wt(x)<=2||wt(x)>=7,Q=y==3;
  t[j]=1-2*(L^Q);zl[j]=L?-2:b?2:-30;zh[j]=L?30:b?2:34;
  if(nonzero)zl[j]=L?-26:b?-22:-30,zh[j]=L?30:b?26:34;
  if(!Q)xl[j]=xh[j]=lo[j]=hi[j]=mid[j]=0;
  else if(L^s)xl[j]=-28,xh[j]=4,lo[j]=-2048,hi[j]=2048,mid[j]=0;
  else{

   bool d=b^(F[x]&1)^parity(x&lastmask)^dbit;
   xl[j]=xh[j]=d?-28:36;lo[j]=d?-1024:0;hi[j]=d?0:1024;mid[j]=d?-1024:1024;
  }
  A[j]=mid[j];B[j]=512;
 }
 int best=INT_MIN;
 for(int p=0;p<rounds;p++){
  int sm=max(128,10240/(1+p/10)),gain=8*d0*1024+16384*1024;
  for(int i=0;i<1024;i++){
    C[i]=A[i]+t[i]*B[i];D[i]=A[i]-t[i]*B[i];
    gain+=A[i]*(A[i]>=0?xl[i]:xh[i])+(B[i]-512)*(B[i]>=512?zl[i]:zh[i]);
  }
  wht(C);wht(D);int den=0;
  for(int i=0;i<1024;i++){
    den+=abs(C[i])+abs(D[i]);
    int c=clamp(int(1024LL*C[i]/sm),-1024,1024),d=clamp(int(1024LL*D[i]/sm),-1024,1024);
    C[i]=c+d;D[i]=c-d;
  }
  assert(!(den%2));gain-=den/2;
  if(!p)assert(gain==low*1024);
  best=max(best,max(0,gain)/1024);
  wht(C);wht(D);
  auto prox=[sm](int x,int y,int l,int h,int a,int b,int m){
   int up=x+int((2048LL*l-y)*sm/2097152);
   int dn=x+int((2048LL*h-y)*sm/2097152);
   return clamp(clamp(m,up,dn),a,b);
  };
  for(int i=0;i<1024;i++){
    A[i]=prox(A[i],C[i],xl[i],xh[i],lo[i],hi[i],0);
    B[i]=prox(B[i],D[i]*t[i],zl[i],zh[i],-1536,2560,512);
  }
 }
 return best;
}
void sec(int graph){
 int F[256],R[2][256];
 int X[2][256],Y[2][256];
 for(int x=0;x<256;x++){
  int b=wt(x)<=2||wt(x)>=7;
  int H=0;for(int i=1;i<8;i++)if(x>>i&1)H+=wt((graph>>id(i,0))&((1<<i)-1)&x); F[x]=H;b^=H&1;
  for(int j:{0,1}){
   Y[j][x]=((wt(x)>>1&1)==j);X[j][x]=Y[j][x]*(1-2*b);
  }
 }
 int d[2],mi[2],W[2][256];vector<int> ord[2];
 for(int i:{0,1}){
  transform(X[i]);transform(Y[i]);int p=0,del=64*(136-16*i);
  for(int x=0;x<256;x++){
   int a=abs(X[i][x]);p=max(p,a);del-=16*max(0,a-16);
   W[i][x]=(136-16*i-a)/2;ord[i].push_back(x);
  }
  for(int k=0;k<256;k++)R[i][k]=min(rankgram(F,i,k)+max(0,-X[i][k])/2,rankgram(F,i,k+256)+max(0,X[i][k])/2);
  sort(ord[i].begin(),ord[i].end(),[&](int a,int b){return W[i][a]<W[i][b];});
  mi[i]=(136-16*i-p)/2;
  assert(del%32==0);d[i]=del/32;
 }
 assert(mi[0]>=10&&mi[1]>=20);
 for(int s=0;s<4;s++){
  int p=(s==1||s==2),ell=s==0?480:s==1?544:512,n=s%2?528:496;
  int H=(152*n+512-16*ell-96*256)/32;
  int lab[]={p,s%2,s%2}; // first three s values, 0:000,1:111,2:100,3:011
  int b0=H-7*192-6*(10+10*p)-d[p];
  for(int u:lab)b0+=40-mi[u]-6*max(3,mi[u]-40);
  // K has a nonzero x polar, so C >= 192.
  gaps[s][0]=max(gaps[s][0],8*b0);assert(b0<0);
  // K marks one label by a nonconstant affine word in x.
  for(int j=0;j<(s<2?1:2);j++){
   int a=lab[j],b=lab[1-j],c=lab[2];
   int allow=H-7*128+(72-8*a)-6*mi[p]-d[p],z=allow-mi[a]-7*(mi[b]+mi[c]);

   if(z<0)continue;

   for(int f:ord[b])for(int g:ord[c]){
    int rem=allow-7*(W[b][f]+W[c][g]);
    if(rem<mi[a])break;
    if(c==b&&g<f)continue;
    for(int h:ord[a]){
     if(rem<W[a][h])break;
     // a = h, a' = k, K has slope h^k
     for(int k:ord[a]){
      if(rem-(4*W[a][h]+3*W[a][k]-3*(72-8*a))<0)break;
      if(k==h)continue;
      int K=(Y[a][0]+abs(Y[a][h^k]))/2;
      int sl=rem-(72-8*a-K)-(4*W[a][h]+3*W[a][k]-3*K)-6*(W[p][k^f^g]-mi[p]);
      if(sl<0)continue;
      marked[s]++;
      int act=3*136-16*(3-a-b-c);
      int odd=36*act-8*(128-K);
      for(int t=0;t<256;t++){
       int x=X[1-a][t^h],y=X[1-b][t^f],z=X[1-c][t^g];
       odd-=abs(x+y+z)+abs(x+y-z)+abs(x-y+z)+abs(x-y-z);
      }
      gaps[s][1]=max(gaps[s][1],8*sl-odd);
      assert(8*sl<odd);
     }
    }
   }
  }
  // K vanishes on the first three labels. Upper bounds on charge left
  // when all three A counts and the last D count take their minima.
  for(int nonzero:{0,1}){
   int zcost=nonzero?6*44:0;
   int cache[512]={};
   int a=lab[0],b=lab[1],c=lab[2];
   int allow=H-6*mi[p]-d[p]-zcost,z=allow-7*(mi[a]+mi[b]+mi[c]);

   if(z<0)continue;

   for(int f:ord[b])for(int g:ord[c]){
    int rem=allow-7*(W[b][f]+W[c][g]);
    if(rem<7*mi[a])break;
    if(c==b&&g<f)continue;
    for(int h:ord[a]){
     if(rem<7*W[a][h])break;
     if(a==b&&h>f)continue;
     int sl=rem-7*W[a][h]-6*(W[p][h^f^g]-mi[p]);
     int r=nonzero?0:R[b][f]+R[c][g]+R[a][h];if(sl<14*r)continue;
     plain[s][nonzero]++;
     int act=3*136-16*(3-a-b-c);
     int odd=36*act;
     for(int t=0;t<256;t++){
       int x=X[1-a][t^h],y=X[1-b][t^f],z=X[1-c][t^g];
       odd-=abs(x+y+z)+abs(x+y-z)+abs(x-y+z)+abs(x-y-z);
     }
     if(8*sl>=odd+96*r)odd=max(odd,opt(F,a,b,h,f,g,8*sl-96*r));
     int rem=8*sl-max(112*r,odd+96*r);
     if(rem<0)continue;
     both[s][nonzero]++;
     int mask=h^f^g,low=20*(136-16*p)+8*d[p];
     for(int bit:{0,1}){
      int dc=(136-16*p-(1-2*bit)*X[p][mask])/2;
      int left=rem-48*(dc-W[p][mask]);
      if(left<0)continue;
      int &score=cache[mask+256*bit];
      if(!score)score=even(F,p,dc,low,mask,bit,nonzero,120);
      if(left+low>=score)score=even(F,p,dc,low,mask,bit,nonzero,1200);
      gaps[s][2+nonzero]=max(gaps[s][2+nonzero],left+low-score);
      assert(left+low<score);
     }
    }
   }
  }
 }
}
int main(){
 for(auto& a:gaps)fill(begin(a),end(a),INT_MIN);
 for(int g:graphs())sec(g);
 for(int s=0;s<4;s++){
  cout<<"case "<<s<<", marked "<<marked[s]<<", plain "<<plain[s][0]<<" "<<plain[s][1]
      <<", even tests "<<both[s][0]<<" "<<both[s][1]<<", largest slack";
  for(int x:gaps[s])cout<<" "<<(x==INT_MIN?"-":to_string(x));
  cout<<"\n";
 }
}
