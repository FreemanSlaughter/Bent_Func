// Full variation at 1024, residual rank two, P=R=0 and S type 10 or 11.
// The proof and normalization are in full4_S.md. Costs in units of 1/504.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
using namespace std;
constexpr int limit=3128*18;
int type; // 1: S=xy, 2: S=xr. Coordinates in x,y,r,s,w order.
int span(int a,int b){return !a&&!b?0:(!a||!b||a==b)?1:2;}
bool inside(int a){return type==1?a<4:(a&~5)==0;}
int ext(int K,int L){
 // Encode Q wedge K + S wedge L. Quotient bits 4,8,16 record xy times r,s,w.
 if(type==1)return (K^L)&28;
 return (K&28)^(L&2?4:0)^((L&24)<<3);
}
int jbound(int E,int F,int G,int Y=-1,int Z=-1){
 // Before specifying Y,Z, omit the comparisons of the discrepancy cubics.
 int best=1000;
 bool dep=span(E,F)<2;
 int paired=!G?(dep?43:40):((!inside(G))?42:40);
 for(int A=0;A<32;A++)for(int B=0;B<32;B++){
  int l[]={A^E,B^F,A^E^B^F^G};
  int k=!!l[0]+!!l[1]+!!l[2],h=span(A,B);
  int g=inside(A)&&inside(B)?0:(!inside(A)&&!inside(B)&&!inside(A^B))?2:1;
  int z=h==0?4:h==1?(g==0?8:10):g==2?13:12;
  int base=24+4*k+z;
  int shear=(!h&&!k)?32:0;
  if(max(base,shear)+paired>=best)continue;
  if(Y<0){best=max(base,shear)+paired;continue;}
  int d[]={ext(4*Y,G^B),ext(4*Z,A),ext(4*(Y^Z),G^F^B)};
  bool high=(Y==1||Z==1||(Y^Z)==1);
  for(int c:{d[0],d[1],d[2],-1}){
   int u=base;
   for(int i=0;i<3;i++){
    if(!l[i]&&c!=d[i])u+=2;
    if(type==1&&c>=0&&l[i]&&span((c^d[i])>>2,l[i]>>2)==2)u++;
   }
   int v=type==1?0:high?(c<0?2:4):3;
   if(!inside(G))v+=v?1:2;
   best=min(best,max(shear,u)+max(paired,40+v));
  }
 }
 return best;
}

int table[32][8][32][2],zero[32][32][32][2];
int wq(int k){return k?16:8;}
int charge(int smax,int v,bool origin,int L,int bad){
 int best=100000;
 for(int s=smax;s>=0;s-=4){
  int mism=L?max(0,s-16):bad?s:0;
  int M=origin?16*s-256:18*s-128*(type==1?3:4);
  for(int e=0;e<=s;e++){
   int x=126*(32-s)+252*e+max(126*v,108*v+9*(M-36*e))+108*max(0,mism-v-e);
   best=min(best,x);
  }
 }
 return best;
}
void init(){
 for(int A=0;A<32;A++)for(int L=0;L<32;L++)for(int m=0;m<2;m++){
  for(int B=0;B<32;B++)
   zero[A][B][L][m]=charge(32>>span(A,B),L>=4?4:0,true,L,m);
  for(int K=0;K<8;K++){
   int s=32-((A?16:0)+wq(K)+wq(K^(A>>2)))/2;
   table[A][K][L][m]=charge(s,(A^L)>=4?4:0,false,L,m);
  }
 }
}
long long compared,extra;
bool possible(int E,int F,int G){
 int J=jbound(E,F,G);
 int cap=limit-(J+20)*504;
 int jj[8][8]={};
 for(int A=0;A<32;A++)for(int B=0;B<32;B++){
  int U=A^E,V=B^F,W=U^V^G;
  // Lower bounds with no mismatch or cubic charge, and maximal common zeros.
  int z=zero[A][B][0][0];
  if(z+table[U][0][U][0]+table[V][0][V][0]+table[W][0][W][0]>cap)continue;
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++){
   int Y=c^b^(E>>2),Z=b^a^Y^((A^B^G)>>2);
   if(!Y||!Z||Y==Z)continue;
   if(z+table[U][a][U][0]+table[V][b][V][0]+table[W][c][W][0]>cap)continue;
   for(int L:{0,1,4,8,12,16,20,24,28}){
    // For a nonzero L only its image mod Q and nonvanishing enter.
    for(int t=0;t<(L?1:8);t++){
     int mask=L?0:t<4?(1<<t):(15^(1<<(t-4)));
     int x=zero[A][B][L][mask&1]+table[U][a][L][(mask>>1)&1]
         +table[V][b][L][(mask>>2)&1]+table[W][c][L][mask>>3];
     // For a singleton mismatch at b0+2c0 or its complement,
     // the coefficients on b,c in U_1+b+c are c0,b0.
     if(L||((t&3)&&((G>>2)^((t&1)?Y:0)^((t&2)?Z:0))))x+=2*504;
     if(x>cap)continue;
     compared++;
     int &p=jj[Y][Z];
     if(!p){extra++;p=jbound(E,F,G,Y,Z);assert(p>=J);}
     if(x+(p-J)*504<=cap)return true;
    }
   }
  }
 }
 return false;
}
int main(){
 for(type=1;type<=2;type++){
  init(); int count=0,open=0;compared=extra=0;
  for(int E=0;E<32;E++)for(int F=E;F<32;F++)for(int G=0;G<32;G++){
   count++;
   if(possible(E,F,G))open++;
  }
  cout<<"S type 1"<<type-1<<", triples "<<count<<", cubic checks "<<compared
      <<", distinct inputs "<<extra<<", open "<<open<<endl;
  assert(count==16896 && open==0);
 }
}
