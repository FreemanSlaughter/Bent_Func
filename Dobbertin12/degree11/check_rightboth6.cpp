// g++ -std=c++17 -O3 -march=native check_rightboth6.cpp -o check_rightboth6
// All prices are multiplied by 56. Matrices on four residual bits use six-bit
// codes. Function tables use 16-bit masks. Affine maps have a five-bit code,
// with the high bit signalling the constant. T[0] is the all-inactive J test.
#include <algorithm>
#include <cstdio>
#include <array>
#include <cassert>
#include <vector>
using namespace std;
inline int wt(int x){return __builtin_popcount(x);}
int V[4],A[32],Q[64],T[7],zeroJ[64][64],zeroF[7][64][64],cost[7][64][64][64],temp[65536];
// Local costs at fixed affine parts q of b (low five bits) and L3 (high).
inline int update(int t,int h,int c,int d,int e,int q,int k){
 int H=Q[h]^A[q&31],C=Q[c]^A[q>>5],M=-1,P=k==1?d:k==2?e:d^e, best=10000;
 if(k){
  for(int a:A){
   M=C|(Q[P]^a);
   best=min(best,7*(16-wt(H))+4*wt(t&~H)+14*wt((M^t)&H));
  }
 }else{
  for(int a:A)for(int b:A){
   M=C|(Q[d]^a)|(Q[e]^b);
   best=min(best,21*wt(H&~t)+14*wt(~H&M&~t)+11*wt(~H&t)+18*wt(~H&~M&t));
  }
 }
 return best;
}
// Enforce affine residual slopes and find the cost at each XOR of constants.
array<int,4> combine(int s,array<int,3> ts,int h,int c,int d,int e){
 int price[4][1024],m[1024],n[1024];
 fill_n(m,1024,100000);fill_n(n,1024,100000);
 for(int k=0;k<4;k++)for(int q=0;q<1024;q++)price[k][q]=update(T[s?(k?ts[k-1]:s):0],h,c,d,e,q,k);
 for(int u=0;u<1024;u++)for(int v=0;v<1024;v++){
  m[u^v]=min(m[u^v],price[0][u]+price[1][v]);
  n[u^v]=min(n[u^v],price[2][u]+price[3][v]);
 }
 array<int,4> out={100000,100000,100000,100000};
 for(int a=0;a<4;a++)for(int i=0;i<1024;i++)out[a]=min(out[a],m[i]+n[i^((a&1)<<4)^((a&2)<<8)]);
 return out;
}

static int P[2][4][1024], table[1<<18];
// Encode the two slope increments and the two constant parities.
int key(int x[]){
 int p=x[0]^x[1]^x[2]^x[3];
 assert(!(p&495));
 auto slopes=[](int z){return (z&15)+((z&480)>>1);};
 return slopes(x[0]^x[1])|(slopes(x[0]^x[2])<<8)|((p&16)<<12)|((p&512)<<8);
}
// Enumerate only quadruples affordable using the other side’s lower bound.
void selectall(int side,int cap,int &ans){
 int B=0,minv[4],order[4],x[4];vector<int> K[4];
 for(int i=0;i<4;i++){
  minv[i]=*min_element(P[side][i],P[side][i]+1024);B+=minv[i];order[i]=i;
 }
 for(int i=0;i<4;i++)for(int j=0;j<1024;j++)if(P[side][i][j]-minv[i]+B<=cap)K[i].push_back(j);
 sort(order,order+4,[&](int i,int j){return K[i].size()<K[j].size();});
 int a=order[0],b=order[1],c=order[2],d=order[3];
 for(int i:K[a])for(int j:K[b]){
  int y=P[side][a][i]+P[side][b][j];
  if(y+minv[c]+minv[d]>cap)continue;
  for(int k:K[c]){
   int z=y+P[side][c][k]; if(z+minv[d]>cap)continue;
   for(int l:{0,16,512,528}){
    int u=i^j^k^l;int w=z+P[side][d][u];if(w>cap)continue;
    x[a]=i;x[b]=j;x[c]=k;x[d]=u;
    int ix=key(x); if(!side)table[ix]=min(table[ix],w);
    else ans=min(ans,max(168,table[ix])+w);
   }
  }
 }
}
int test(int s,array<int,3> ts,int h,int c,int d,int e,int jmin,int fmin){
 for(int k=0;k<4;k++)for(int q=0;q<1024;q++){
  P[0][k][q]=update(0,h,c,d,e,q,k);
  P[1][k][q]=update(T[k?ts[k-1]:s],h,c,d,e,q,k);
 }
 fill_n(table,1<<18,99999);int ans=99999;
 int base=14*56+28*14-7*(16-wt(T[s]));
 selectall(0,1444-base-fmin,ans);
 selectall(1,1444-base-max(168,jmin),ans);
 return ans+base;
}

int main(){
 for(int i=0;i<4;i++)for(int x=0;x<16;x++)V[i]|=((x>>i)&1)<<x;
 for(int x=0;x<32;x++){A[x]=-(x>>4)&65535;for(int i=0;i<4;i++)if(x>>i&1)A[x]^=V[i];}
 for(int x=0;x<64;x++){int b=1;for(int i=0;i<4;i++)for(int k=0;k<i;k++){if(x&b)Q[x]^=V[i]&V[k];b<<=1;}}
 T[1]=Q[33];T[2]=Q[33]^65535;T[3]=Q[1]^65535;T[4]=Q[1]^V[2];T[5]=Q[1]^V[3];T[6]=Q[1]^V[2]^V[3];
 for(int h=0;h<64;h++)for(int s=0;s<7;s++){
  int t=T[s];
  for(int c=0;c<64;c++){
   int best=9999;
   for(int a:A)for(int b:A){int R=Q[h]^a,L=Q[c]^b;
    best=min(best,21*wt(R&~t)+14*wt(~R&L&~t)+11*wt(~R&t));
   }
   if(!s)zeroJ[h][c]=best;else zeroF[s][h][c]=best;
  }
  for(int M=0;M<65536;M++){
   int best=9999;
   for(int a:A){int R=Q[h]^a;
    best=min(best,7*(16-wt(R))+4*wt(t&~R)+14*wt((M^t)&R));
   }
   temp[M]=best;
  }
  for(int c=0;c<64;c++)for(int d=0;d<64;d++){
   int best=9999;
   for(int a:A)for(int b:A)best=min(best,temp[(Q[c]^a)|(Q[d]^b)]);
   cost[s][h][c][d]=best;
  }
 }
 for(int s:{1,2,3,4}){
  array<int,3> ts;
  if(s==1)ts={2,2,2};if(s==2)ts={1,2,2};if(s==3)ts={4,5,6};if(s==4)ts={3,5,6};
  int n=0,first=0,second=0;
  for(int h=0;h<64;h++)for(int c=0;c<64;c++)for(int d=0;d<64;d++)for(int e=0;e<64;e++){
   int J=14*56,F=28*14-7*(16-wt(T[s]));
   int j=0,f=0;
   for(int q:{0,c,d,e,c^d,c^e,d^e,c^d^e}){j=max(j,zeroJ[h][q]);f=max(f,zeroF[s][h][q]);}
   int i=0;
   for(int m:{d,e,d^e}){
    j+=cost[0][h][c][m];f+=cost[ts[i++]][h][c][m];
   }
   J=max(17*56,J+j);F+=f;

   if(J+F<=1444){
    first++;
    auto jmin=combine(0,ts,h,c,d,e);auto fmin=combine(s,ts,h,c,d,e);
    int z=99999;
    for(int a=0;a<4;a++){
      int x=max(17*56,14*56+jmin[a]);
      int y=28*14-7*(16-wt(T[s]))+fmin[a];
      if(x+y<z){z=x+y;J=x;F=y;}
    }
    if(z>1444)continue;
    second++;
    int z2=test(s,ts,h,c,d,e,*min_element(jmin.begin(),jmin.end()),*min_element(fmin.begin(),fmin.end()));
    if(z2>1444)continue;
    assert(z2==1432 && s>=3 && !h && !c && d<=1 && e<=1 && (d||e));
    // For these rows J's elementary lower price above 14 is already 168.
    assert(j==168);
    assert(28*14-7*(16-wt(T[s]))+*min_element(fmin.begin(),fmin.end())>=480);
    n++;
   }
  }
  printf("Zero class active %d. Surviving tuples %d, %d, %d.\n",
         wt(T[s]),first,second,n);
  assert(n==(s<3 ? 0 : 3));
 }
}
