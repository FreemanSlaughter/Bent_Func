// Biased J8, weight 256 of T+M, W with a pure cubic on x. Graph routine adapted from check_biascells.cpp.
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

using Bits=array<unsigned long long,4>;
void setb(Bits&a,int j){a[j/64]|=1ULL<<(j%64);}
int dot(const Bits&a,const Bits&b){int z=0;for(int i=0;i<4;i++)z+=__builtin_popcountll(a[i]&b[i]);return z;}
struct Plane{
 Bits fs[8];int t[8],hi[2],o;int a,b,c;
};
vector<Plane> ps;
void init(){
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++)if((a^b)>b)for(int c=b+1;c<256;c++)if((c^a)>c&&(c^b)>c&&(c^a^b)>c){
  Plane p{};p.a=a;p.b=b;p.c=c;int k[8]={};
  for(int x=0;x<256;x++){
   int i=parity(x&a)+2*parity(x&b)+4*parity(x&c);
   setb(p.fs[i],x);p.t[i]+=!(wt(x)&2);k[i]+=wt(x)<=1||x==255;
  }
  sort(k,k+8);int key=0;for(int i:k)key=key*10+i;
  static map<int,int> price={{11116,44},{11125,58},{11134,58},{2224,72},{111124,68},{11233,70},{111223,70},{11111113,82},{22222,76},{1111222,80}};
  p.o=price.at(key);
  for(int i:p.t){p.hi[0]=max(p.hi[0],i);p.hi[1]=max(p.hi[1],32-i);}
  ps.push_back(p);
 }
 assert(ps.size()==97155);
 sort(ps.begin(),ps.end(),[](auto&a,auto&b){return a.o<b.o;});
}
struct Choice{int k,f;Bits A;};
int H[]={1364,1484,1348,1500},HH[]={1904,1984,1848,2040};
long cnt[4],fin[4],fin2[4],gr[4];
int top1[4],top2[4],slackodd[4]; long trials[4]; int heavy[4],medium[4];
int low(int k,int t){return 224-t+7*k-6*min({k,t,(k+t-10)/2});}
void calc(int g){
 int X[2][256],phas[256];
 for(int x=0;x<256;x++){
   int b=wt(x)<=2||wt(x)>=7;
   for(int i=1;i<8;i++)if(x>>i&1)b^=parity((g>>id(i,0))&((1<<i)-1)&x);
   phas[x]=b;
   for(int j:{0,1})X[j][x]=((wt(x)>>1&1)==j)*(1-2*b);
 }
 int d[2],mi[2];vector<Choice> cand[2];
 for(int s:{0,1}){
  transform(X[s]);int p=0,del=64*(136-16*s);
  for(int m=0;m<256;m++){
   int a=abs(X[s][m]);p=max(a,p);del-=16*max(0,a-16);
  }
  mi[s]=(136-16*s-p)/2;d[s]=del/32;
 }
 int lim[4],lim2[4],mi0[4];
 bool tryit=false;
 for(int r=0;r<4;r++){
  int p=r==1||r==2,s=r%2;
  lim[r]=H[r]-d[p];lim2[r]=HH[r]-192*6;
  // Heavy row of weight 96, contained in a hyperplane. Medium at least 64.
  for(int j=0;j<2;j++){
   int a=j?s:p,b=j?p:s;
   heavy[r]=max(heavy[r],lim[r]-6*44-60-low(mi[b],24)-low(mi[s],24)-(6*96+mi[a]+24+8*a));
   medium[r]=max(medium[r],lim2[r]-60-low(mi[b],24)-low(mi[s],24)-(6*64+mi[a]));
  }
  mi0[r]=60+low(mi[p],24)+2*low(mi[s],24);
  if(mi0[r]<=max(lim[r]-44*6,lim2[r]))tryit=true;
 }
 if(!tryit)return;
 for(int s:{0,1}){
  for(int m=0;m<512;m++){
   int k=(136-16*s-(1-2*(m>>8))*X[s][m&255])/2;
   Choice a{k,m,{}};
   for(int x=0;x<256;x++)if((wt(x)>>1&1)==s && (phas[x]^parity(x&m)^(m>>8)))setb(a.A,x);
   cand[s].push_back(a);
  }
  sort(cand[s].begin(),cand[s].end(),[](auto&a,auto&b){return a.k<b.k;});
 }
 int w[4]={};
 for(auto &P:ps){
   bool can=false;int lb[4]={};
   for(int r=0;r<4;r++){
    int p=r==1||r==2,s=r%2;
    lb[r]=60+low(mi[p],P.hi[p])+2*low(mi[s],P.hi[s]);
    can|=lb[r]<=max(lim[r]-6*P.o,lim2[r]);
   }
   if(!can)continue;
   int e[2][8],dd[2][8],mm[2]={INT_MAX,INT_MAX},md[2]={INT_MAX,INT_MAX};
   for(int s=0;s<2;s++){
    for(int f=0;f<8;f++){
     int t=s?32-P.t[f]:P.t[f];
     int l=999,h=999;
     for(auto&a:cand[s]){
      if(a.k-t>=h&&224+7*a.k-7*t>=l)break;
      int v=dot(a.A,P.fs[f]);
      l=min(l,224+7*a.k-t-6*v);h=min(h,a.k+t-2*v);
     }
     e[s][f]=l;dd[s][f]=h;mm[s]=min(mm[s],l);md[s]=min(md[s],h);
    }
   }
   for(int r=0;r<4;r++){
    int p=r==1||r==2,s=r%2;
    int n=max(lim[r]-6*P.o,lim2[r]);
    if(6*md[p]+mm[p]+2*mm[s]>n)continue;
    cnt[r]++;w[r]++;
    for(int a=0;a<8;a++)if(6*md[p]+e[p][a]+2*mm[s]<=n)
    for(int b=0;b<8;b++)for(int c=b;c<8;c++){
     if(s==p&&a>b)continue;
     int o=max(P.o,a==b&&b==c?44:(a==b||b==c||c==a)?58:64);
     int sum=6*dd[p][a^b^c]+e[p][a]+e[s][b]+e[s][c];
     int v=lim[r]-6*o-sum,h=lim2[r]-sum;
     if(v>=0)fin[r]++;
     if(h>=0)fin2[r]++;
     top1[r]=max(top1[r],v);top2[r]=max(top2[r],h);
     if(v>=0){
      int f0[]={a,b,c};int sl[]={p,s,s};int row[3];
      auto rec=[&](auto &rec,int j,int slack)->void{
       if(j<3){
        int w=sl[j],f=f0[j],t=w?32-P.t[f]:P.t[f];
        for(auto& ch:cand[w]){
         int y=224+7*ch.k-t-e[w][f];
         if(y-6*t>slack)break;
         int z=slack-y+6*dot(ch.A,P.fs[f]);
         if(z<0)continue;
         row[j]=ch.f;
         rec(rec,j+1,z);
        }
        return;
       }
       int act=0,l=0;for(int i=0;i<3;i++){
        act+=120+16*sl[i];l+=sl[i]?P.t[f0[i]]:32-P.t[f0[i]];
       }
       int z=8*slack+8*l-36*act;
       for(int i=0;i<256;i++){
        int x=X[1-p][i^(row[0]&255)],y=X[1-s][i^(row[1]&255)],w=X[1-s][i^(row[2]&255)];
        z+=abs(x+y+w)+abs(x+y-w)+abs(x-y+w)+abs(x-y-w);
       }
       trials[r]++;slackodd[r]=max(slackodd[r],z);
       assert(z<0);
      };
      rec(rec,0,v);
     }
    }
   }
 }
 for(int r=0;r<4;r++)gr[r]+=w[r]>0;
}
int main(){
 for(auto z:{top1,top2,slackodd,heavy,medium})fill_n(z,4,INT_MIN);
 init();
 for(int g:graphs())calc(g);
 for(int r=0;r<4;r++){
  cout<<"Pure cubic "<<r<<" heavy/medium "<<heavy[r]<<" "<<medium[r]<<" graphs "<<gr[r]<<" planes "<<cnt[r]<<" offsets "<<fin[r]<<" large V "<<fin2[r]<<" odd trials "<<trials[r]<<" max scaled slack ";
  if(trials[r])cout<<slackodd[r];else cout<<"none";
  cout<<endl;
  assert(heavy[r]<0 && medium[r]<0 && fin2[r]==0);
 }
}
