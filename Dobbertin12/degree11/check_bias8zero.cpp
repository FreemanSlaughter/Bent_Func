// C=0 and W nonzero in bias8zero.md. Graph routines from check_bias8half.cpp.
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
  sort(s,s+n);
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

int signL[256],capZ[256];
vector<int> slopes;
int isB(int x){return wt(x)<=2||wt(x)>=7;}
int isL(int x){return wt(x)>>1&1;}
void setup(){
 for(int x=0;x<256;x++){
  signL[x]=1-2*isL(x);
  capZ[x]=34-4*isL(x)-8*(1-isL(x))*isB(x);
 }
 transform(signL);
 for(int x:signL)assert(abs(x)==16);
 for(int a=1;a<256;a++){
  for(int c=0;c<2;c++){
   int h[256]={},count=0,mass=0;
   for(int x=0;x<256;x++)if(c^parity(a&x)){
    if(!isL(x))count+=!isB(x);
    else h[x]=1-2*isB(x),mass++;
   }
   assert(count>=56);
   transform(h);
   int best=0;
   for(int v:h)best=max(best,abs(v));
   int charge=count+(mass-best)/2;
   assert(charge>=78||charge==64);
   if(charge==64)slopes.push_back(a);
  }
 }
 sort(slopes.begin(),slopes.end());
 slopes.erase(unique(slopes.begin(),slopes.end()),slopes.end());
 assert(slopes.size()==45);
}

int penalty(int *h,int slope){
 int v[256],ties=0,gap=64;
 for(int x=0;x<256;x++){
  int k=abs(h[x^slope]);
  v[x]=k<16?signL[x]/8:0;
  if(k==16)ties++;else gap=min(gap,4*abs(k-16));
 }
 transform(v);
 int d=0;
 for(int x=0;x<256;x++)d=max(d,abs(v[x])-capZ[x]-2*ties);
 return 2*d*gap;
}

long tested[2][4]={},late[2][4]={};
int best0=INT_MIN,best1=INT_MIN;
void examine(int graph){
 int H[2][256],W[2][256],delta[2],low[2];
 vector<int> ord[2];
 for(int x=0;x<256;x++){
  int b=isB(x);
  for(int i=1;i<8;i++)if(x>>i&1)b^=parity((graph>>id(i,0))&((1<<i)-1)&x);
  for(int j:{0,1})H[j][x]=(isL(x)==j)*(1-2*b);
 }
 for(int i:{0,1}){
  transform(H[i]);
  delta[i]=64*(136-16*i);
  for(int x=0;x<256;x++){
   int a=abs(H[i][x]);
   delta[i]-=16*max(0,a-16);
   W[i][x]=(136-16*i-a)/2;
   ord[i].push_back(x);
  }
  sort(ord[i].begin(),ord[i].end(),[&](int a,int b){return W[i][a]<W[i][b];});
  low[i]=W[i][ord[i][0]];
 }
 for(int s=0;s<4;s++)for(int stage=0;stage<2;stage++){
  int a=(s==1||s==2),b=s%2;
  int ell=s==0?480:s==1?544:512,n=s%2?528:496;
  int remain=152*n+512-16*ell-96*256-delta[a]-192*(low[a]+(stage?64:44));
  if(remain<224*(low[a]+2*low[b]))continue;
  for(int i:ord[b])for(int j:ord[b]){
   int z=remain-224*(W[b][i]+W[b][j]);
   if(z<224*low[a])break;
   if(j<i)continue;
   for(int k:ord[a]){
    int left=z-224*W[a][k];
    if(left<0)break;
    if(a==b&&k>i)continue;
    if(stage){
     int cost=256;
     for(int ell:slopes)cost=min(cost,W[a][k^i^j^ell]);
     left-=192*(cost-low[a]);
     if(left<0)continue;
    }
    tested[stage][s]++;
    int odd=36*(360+16*(a+2*b));
    for(int r=0;r<256;r++){
     int x=H[1-a][r^k],y=H[1-b][r^i],z=H[1-b][r^j];
     odd-=abs(x+y+z)+abs(x+y-z)+abs(x-y+z)+abs(x-y-z);
    }
    left-=4*max(0,odd);
    if(left<0)continue;
    late[stage][s]++;
    if(!stage)best0=max(best0,left);
    else best1=max(best1,left-penalty(H[a],i^j^k));
   }
  }
 }
}
int main(){
 setup();
 for(int g:graphs())examine(g);
 for(int stage=0;stage<2;stage++)
  for(int s=0;s<4;s++)
   cout<<stage<<" "<<s<<" "<<tested[stage][s]<<" "<<late[stage][s]<<endl;
 cout<<"Maximum remainders "<<best0<<" "<<best1<<endl;
 assert(best0==5952 && best1<0);
}
