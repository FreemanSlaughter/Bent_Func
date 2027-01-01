// Rank-eight, biased u=256, positive C and no pure x cubic. Graphs from check_bias8half.cpp.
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


vector<pair<int,int>> normals;
void fillnorm(){
 int z[256],p[256];
 for(int i=0;i<256;i++){
  int s=wt(i)>>1&1,b=wt(i)<=2||wt(i)>=7;
  z[i]=s*(1-2*b);p[i]=(1-s)*(1-2*b);
 }
 transform(z);transform(p);
 for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((i^j)>j){
  vector<int>o;
  for(int a:{1,-1})for(int b:{1,-1}){
   int mx=0;
   for(int x=0;x<256;x++)mx=max(mx,abs(z[x]+a*z[x^i]+b*z[x^j]+a*b*z[x^i^j]));
   o.push_back(32+(p[0]+a*p[i]+b*p[j]+a*b*p[i^j]-mx)/8);
  }
  sort(o.begin(),o.end());
  if(o[0]<30){
   assert(o[0]==22 && o[1]==42);
   normals.emplace_back(i,j);
  }
 }
 assert(normals.size()==120);
}
int survivors=0, coarse_max=-10000;
void terminal(const int *row,int slope,int slack){
 int r[256],rI[256];
 for(int x=0;x<256;x++){
  int b=wt(x)<=2||wt(x)>=7;
  r[x]=1-2*((wt(x)>>1)&1);
  rI[x]=(r[x]==1 && b);
 }
 transform(r);transform(rI);
 int score=0;
 for(int x=0;x<256;x++){
  int c=abs(row[x^slope]),v=r[x]*rI[x]/16;
  assert(abs(r[x])==16 && abs(2*rI[x])<=20);
  assert(c==16 || abs(c-16)>=8);
  if(c<16 || (c==16 && v<0))score+=8*v;
 }
 assert(score==1232 && slack<=96);
 survivors++;
}
void scan(int graph){
 int X[2][256],Y[2][256],V[2][256],delta[2];
 vector<int> order[2];
 for(int x=0;x<256;x++){
  int b=wt(x)<=2||wt(x)>=7;
  for(int i=1;i<8;i++)if(x>>i&1)b^=parity((graph>>id(i,0))&((1<<i)-1)&x);
  for(int j:{0,1}){
   Y[j][x]=((wt(x)>>1&1)==j);X[j][x]=Y[j][x]*(1-2*b);
  }
 }
 for(int j:{0,1}){
  transform(X[j]);transform(Y[j]);int del=64*Y[j][0];
  for(int t=0;t<256;t++){
   int v=abs(X[j][t]);
   del-=16*max(0,v-16);
   V[j][t]=(Y[j][0]-v)/2;
   assert(V[j][t]>=10+10*j);
   order[j].push_back(t);
  }
  sort(order[j].begin(),order[j].end(),[&](int a,int b){return V[j][a]<V[j][b];});
  assert(del%32==0 && del>=32*78);
  delta[j]=del/32;
 }
 for(int s=0;s<4;s++){
  int p=(s==1||s==2),q=s%2,ell=s==0?480:s==1?544:512,n=q?528:496;
  int H=(152*n+512-16*ell-96*256)/32;
  int d0=10+10*p;
  int allow=H-delta[p]-6*44-6*d0;
  assert(allow<6*192);
  int minimum=V[p][order[p][0]]+2*V[q][order[q][0]];
  if(allow<7*minimum)continue;
  for(int f:order[q])for(int g:order[q]){
   int rem=allow-7*(V[q][f]+V[q][g]);
   if(rem<7*V[p][order[p][0]])break;
   if(g<f)continue;
   for(int h:order[p]){
    int left=rem-7*V[p][h];
    if(left<0)break;
    if(p==q && h>f)continue;
    int k[3]={V[p][h],V[q][f],V[q][g]},tot=k[0]+k[1]+k[2];
    int big=max({k[0],k[1],k[2]}),pair=tot-min({k[0],k[1],k[2]});
    int multi=max(48,128-pair),large=max(0,160-pair);
    int u112=max(0,112-big),u96=max(28,96-big),u64=max(24,64-big);
    if(left<6*min({multi,large,u112,u96+8,u64}))continue;
    int odd=36*(360+16*(p+2*q));
    for(int t=0;t<256;t++){
     int a=X[1-p][t^h],b=X[1-q][t^f],c=X[1-q][t^g];
     odd-=abs(a+b+c)+abs(a+b-c)+abs(a-b+c)+abs(a-b-c);
    }
    assert(8*left<48*multi+max(8*48,odd));
    assert(8*left<48*large+max(0,odd));
    assert(8*left<48*u112+max(0,odd));
    assert(8*left<48*(u96+8)+max(8*28,odd));
    int slack=8*left-48*u64-max(8*24,odd);
    coarse_max=max(coarse_max,slack);
    if(slack<0)continue;
    assert(slack<48*15);
    int last=h^f^g;
    for(int mark=0;mark<3;mark++){
     int j=mark?q:p;
     int z=mark==0?h:mark==1?f:g;
     if(8*left<48*max(24,64-k[mark])+max(8*24,odd))continue;
     for(auto [i,l]:normals)for(int a:{1,-1})for(int b:{1,-1}){
      auto piece=[&](int*r,int t=0){return (r[t]+a*r[t^i]+b*r[t^l]+a*b*r[t^i^l])/4;};
      int count=piece(Y[j]),hh=64-count;
      int act=piece(X[j],z);
      int dl=(Y[p][0]-abs(X[p][last]-2*piece(X[p],last)))/2;
      int extra=10000;
      for(int c:{1,-1}){
       int kh=(Y[j][0]-c*X[j][z])/2;
       extra=min(extra,7*(kh-k[mark])+6*(count+c*act)/2);
      }
      int r=8*(left-extra-7*hh-6*(dl-d0))-max(0,odd-8*hh);
      if(r>=0)terminal(X[p],last,r);
     }
    }
   }
  }
 }
}
int main(){
 fillnorm();for(int g:graphs())scan(g);
 cout<<coarse_max<<" "<<survivors<<"\n";
 assert(coarse_max==680 && survivors==8);
}
