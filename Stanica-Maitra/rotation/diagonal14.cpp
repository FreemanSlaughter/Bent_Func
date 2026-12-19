// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <iostream>
#include <cstdint>
#include <cassert>
#include <cstdlib>
#include <algorithm>
using namespace std;
using U=uint64_t; using I=uint32_t;
static inline int low(U x){return __builtin_ctzll(x);}
static inline I bit(int i){return I(1)<<i;}
struct Row {
  I l[31]; U q[36];
  void add(const Row &r){
    for(int i=0;i<31;++i)l[i]^=r.l[i];
    for(int i=0;i<36;++i)q[i]^=r.q[i];
  }
};
Row base,lin[25],pairR[25][25];
U sq[30][30],target;
I targetL;
I cubicL[25][25][25]; U cubicQ[25][25][25];
struct Block {U a[30];};
Block bil[5][64];
U dig[5][64];
void input(){
 int n; cin>>n;
 while(n--){
   U k,b;I a;cin>>k>>a>>b;
   if(k==U(1)<<60){target=b;targetL=a;continue;}
   int v[3],d=0;
   for(;k;k&=k-1)v[d++]=low(k);
   if(d==2 && v[0]>=25){
     assert(!a && v[1]<55);
     int i=v[0]-25,j=v[1]-25;sq[i][j]=sq[j][i]=b;continue;
   }
   int idx=35;
   if(d && v[d-1]>=25)idx=v[--d]-25;
   if(d==3){
     assert(idx==35);
     cubicL[v[0]][v[1]][v[2]]=a;cubicQ[v[0]][v[1]][v[2]]=b;continue;
   }
   Row &r=d==0?base:d==1?lin[v[0]]:pairR[v[0]][v[1]];
   r.q[idx]=b;
   if(idx<30)r.l[idx]=a;
   else if(idx==35)r.l[30]=a;
   else assert(!a);
 }
 assert(cin);
 for(int j=0;j<5;j++)for(int i=0;i<64;i++)
  for(I s=i;s;s&=s-1){
    int u=j*6+low(s);
    for(int k=0;k<30;k++)bil[j][i].a[k]^=sq[u][k];
    for(I y=s&(s-1);y;y&=y-1)dig[j][i]^=sq[u][j*6+low(y)];
  }
}
struct Counts {U all,cons,trials,hits;};
static inline U dot(const U *x,I s){
 U w=0;for(;s;s&=s-1)w^=x[low(s)];return w;
}
static inline U form(const Row &P,I x,U *out){
  U t=dot(P.q,x);
  for(int k=0;k<30;k++)out[k]=0;
  for(int j=0;j<5;j++){
    I s=(x>>(6*j))&63;
    t^=dig[j][s];
    for(I y=s;y;y&=y-1)t^=out[6*j+low(y)];
    for(int k=0;k<30;k++)out[k]^=bil[j][s].a[k];
  }
  return t;
}
struct Tail {
  U pv[5];int k[5],n=0;
  void add(U x){
    x=reduce(x);
    if(x){k[n]=low(x);pv[n++]=x;}
  }
  U reduce(U x)const{
    for(int j=0;j<n;j++)x^=(U(0)-((x>>k[j])&1))&pv[j];
    return x;
  }
};
void visit(I a, const Row &P,I sol,const I *ker,int m,Counts &c){
 Tail R;
 for(int i=0;i<5;i++)R.add(P.q[30+i]);
 U v[30],d[31],b[31][31];
 U y=R.reduce(P.q[35]^form(P,sol&0x3fffffff,v)^((sol>>30)?target:0));
 for(int i=0;i<m;i++){
   I x=ker[i]&0x3fffffff;
   U w[30];
   d[i]=R.reduce(form(P,x,w)^dot(v,x)^((ker[i]>>30)?target:0));
   for(int j=0;j<i;j++)b[i][j]=R.reduce(dot(w,ker[j]&0x3fffffff));
 }
 auto hit=[&](I g){
   I x=sol;
   for(;g;g&=g-1)x^=ker[low(g)];
   U val=P.q[35]^form(P,x&0x3fffffff,v)^((x>>30)?target:0);
   for(I t=0;t<32;t++)if(val==dot(P.q+30,t)){
     U id=a|(U(x&0x3fffffff)<<25)|(U(t)<<55)|(U(x>>30)<<60);
     ++c.hits;
     #pragma omp critical
     {cout<<id<<'\n';}
   }
 };
 c.trials+=U(1)<<m;
 if(!y)hit(0);
 for(I g=1;g<bit(m);g++){
   int i=low(g);
   y^=d[i];
   if(i){
     y^=b[i][i-1];
     for(int j=0;j<i;j++)d[j]^=b[i][j];
   }
   if(!y)hit(g^(g>>1));
 }
}
void solve(I a,const Row &P, Counts &c){
 ++c.all;
 I vec[32]={},lab[32],ker[31];int m=0;
 for(int i=0;i<=30;i++){
   I x=i==30?targetL:P.l[i],y=bit(i);
   while(x){
     int k=low(x);
     if(!vec[k]){vec[k]=x;lab[k]=y;break;}
     x^=vec[k];y^=lab[k];
   }
   if(!x)ker[m++]=y;
 }
 I x=P.l[30],y=0;
 while(x){
   int k=low(x);
   if(!vec[k])return;
   x^=vec[k];y^=lab[k];
 }
 ++c.cons;
 visit(a,P,y,ker,m,c);
}
void block(I start,Counts& c){
 constexpr int h=10;
 Row P=base,Lin[h],B[h][h];
 for(int i=0;i<h;i++){
   Lin[i]=lin[i];
   for(int j=0;j<i;j++)B[j][i]=pairR[j][i];
 }
 for(I s=start;s;s&=s-1){
   int i=low(s);
   P.add(lin[i]);
   for(int j=0;j<h;j++){
     Lin[j].add(pairR[j][i]);
     for(int k=0;k<j;k++){
        B[k][j].l[30]^=cubicL[k][j][i];
        B[k][j].q[35]^=cubicQ[k][j][i];
     }
   }
   for(I t=s&(s-1);t;t&=t-1){
     int j=low(t);
     P.add(pairR[i][j]);
     for(int k=0;k<h;k++){
       Lin[k].l[30]^=cubicL[k][i][j];
       Lin[k].q[35]^=cubicQ[k][i][j];
     }
     for(I u=t&(t-1);u;u&=u-1){
       int k=low(u);
       P.l[30]^=cubicL[i][j][k]; P.q[35]^=cubicQ[i][j][k];
     }
   }
 }
 solve(start,P,c);
 for(I g=1;g<bit(h);g++){
   int i=low(g);
   I t=(g^(g>>1));
   P.add(Lin[i]);
   for(I x=t&~bit(i);x;x&=x-1){
     int j=low(x);
     P.add(B[min(i,j)][max(i,j)]);
     for(I y=x&(x-1);y;y&=y-1){
        int k=low(y);
        int a=min(i,j),b=max(i,k),d=i+j+k-a-b;
        P.l[30]^=cubicL[a][d][b]; P.q[35]^=cubicQ[a][d][b];
     }
   }
   solve(start|t,P,c);
 }
}
int main(int argc,char**argv){
 input();
 int lim=argc>1?atoi(argv[1]):32768;
 Counts total={};
 #pragma omp parallel
 {
   Counts c={};
   #pragma omp for schedule(dynamic,4)
   for(int i=0;i<lim;i++)block(I(i)<<10,c);
   #pragma omp critical
   {total.all+=c.all;total.cons+=c.cons;total.trials+=c.trials;total.hits+=c.hits;}
 }
 cout<<"counts "<<total.all<<" "<<total.cons<<" "<<total.trials<<" "<<total.hits<<endl;
}
