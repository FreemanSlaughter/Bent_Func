#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
using namespace std;

constexpr int n=93,pad=96;
using Row=array<int16_t,pad>;
alignas(64) Row A[n],C[2],temp;
uint64_t seed=35459432;
uint32_t rng(){
  seed^=seed>>12; seed^=seed<<25; seed^=seed>>27;
  return (seed*2685821657736338717ULL)>>32;
}
int pick(int n){return uint64_t(rng())*n>>32;}
int rot(int i){return ((i<<1)&2047) | (i>>10);}
int orbit[2048], reps[93];
int perm[2][93];
int ca,cb,pos[2],bestpeak=10000,bestscore=1000000;
long long evaluations=0;

void init(){
  int cnt=0;fill_n(orbit,2048,-1);
  for(int i=1;i<2047;i++)if((popcount((unsigned)i)&1)==0&&orbit[i]<0){
    reps[cnt]=i;
    int j=i;
    do{orbit[j]=cnt;j=rot(j);}while(j!=i);cnt++;
  }
  assert(cnt==n);
  for(int i=1;i<2047;i++)if(orbit[i]>=0)
    for(int k=0;k<n;k++)
      A[orbit[i]][k]+=1-2*(__builtin_parity(i&reps[k]));
}
void save(int peak,int score){
 cerr<<evaluations<<" ["<<ca<<","<<cb<<"] peak "<<peak<<", loss "<<score<<"\n";
 ofstream out("best.txt");
 out<<peak<<" "<<ca<<" "<<cb<<"\n";
 for(int b=0;b<2;b++){
  int x[93]={};
  for(int j=pos[b];j<n;j++) x[perm[b][j]]=1;
  for(int i:x)out<<i;
  out<<'\n';
 }
}
void setup(int b,int c){
  pos[b]=(n+c)/2;
  for(int j=0;j<n;j++){
    perm[b][j]=j;
    swap(perm[b][pick(j+1)],perm[b][j]);
  }
  C[b].fill(1);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)C[b][j]+=(i<pos[b]?1:-1)*A[perm[b][i]][j];
}
int main(int argc,char**argv){
  init();
  int rounds=argc>1?atoi(argv[1]):1000,steps=argc>2?atoi(argv[2]):100000;
  seed=argc>3?atoll(argv[3]):2322349;
  for(int r=0;r<rounds;r++){
    do{
      ca=pick(4)*2-3;
      cb=pick(4)*2-3;
    }while(abs(ca)==3&&abs(cb)==3);
    setup(0,ca);setup(1,cb);
    int thresh=44+pick(6)*2, score=1000000000;
    double T0=300+pick(1800), Tmin=1+pick(100);
    double T=T0,scale=exp(log(Tmin/T0)/steps);
    for(int s=0;s<steps;s++){
      int b=pick(2),j=pick(pos[b]),k=pos[b]+pick(n-pos[b]);
      Row &Hi=A[perm[b][j]],&Hj=A[perm[b][k]],&x=C[b],&y=C[1-b];
      int16_t m=0;
      int loss=0;
      for(int i=0;i<pad;i++){
        int16_t t=x[i]+2*(Hj[i]-Hi[i]);temp[i]=t;
        int16_t z=abs(t)+abs(y[i]);
        m=max(m,z);
        int16_t e=max<int>(0,z-thresh);
        loss+=e*e;
      }
      evaluations++;
      T*=scale;
      bool acc=loss<=score || (loss-score<22*T&&exp((score-loss)/T)*4294967296.0>rng());
      if(acc||m<=bestpeak){
        swap(perm[b][j],perm[b][k]);
        if(m<=bestpeak){
          int metric=0;
          for(int i=0;i<n;i++){int e=max(0,abs(temp[i])+abs(y[i])-52); metric+=e*e;}
          if(m<bestpeak||metric<bestscore){bestpeak=m; bestscore=metric;save(m,metric);}
        }
        if(acc){score=loss;x=temp;}
        else swap(perm[b][j],perm[b][k]);
      }
    }
  }
  cout<<"Evaluations "<<evaluations<<" best peak "<<bestpeak<<" loss "<<bestscore<<'\n';
}
