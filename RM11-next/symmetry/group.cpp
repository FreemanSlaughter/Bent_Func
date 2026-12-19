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
constexpr int pad=192;
using Row=array<int16_t,pad>;
alignas(64) Row A[pad],C,temp;
uint64_t seed=35459432;
uint32_t rng(){
  seed^=seed>>12; seed^=seed<<25; seed^=seed>>27;
  return (seed*2685821657736338717ULL)>>32;
}
int pick(int n){return uint64_t(rng())*n>>32;}
int orbit[2048], reps[2048],weights[2048],sgn[pad];
int n,bestpeak=10000,bestscore=1000000;
long long evaluations=0;
int tr(int x,int p,int t){
 int a=1;
 for(int i=0;i<p;i++){a*=2;if(a>=8)a^=11;}
 for(int i=0;i<t;i++){x*=2;if(x>=8)x^=11;}
 return x;
}
int power[8]={0,1,2,4,3,6,7,5};
int reduce(int x,int m,int add){
  if(!x)return 0;
  int a=find(power,power+8,x)-power-1;
  return power[1+(a*m+add+7)%7];
}
int map(int x,int z,int t,int b){
  int y=0;
  for(int k=0;k<3;k++)
    y|=reduce((x>>(3*k))&7,1<<t,((b&1)&&k==2)?-z:z)<<(3*k);
  int c=x>>9; if(c&&(b&2))c=1+(c+t-1)%3;
  return y+(c<<9);
}
void init(int g){
 fill_n(orbit,2048,-1);
 n=0;
 for(int i=0;i<2048;i++)if(orbit[i]<0){
   reps[n]=i;
   for(int z=0;z<7;z++)for(int t=0;t<3;t++)orbit[map(i,z,t,g)]=n;
   n++;
 }
 assert(n<=pad);
 for(int j=0;j<2048;j++){
   Row y{};
   for(int i=0;i<2048;i++)y[orbit[i]]+=1-2*__builtin_parity(i&j);
   int a=0;
   while(a<pad&&weights[a]){
     int d=0;for(;d<n&&A[d][a]==y[d];d++);
     if(d==n)break;
     a++;
   }
   assert(a<pad);weights[a]++;
   for(int i=0;i<n;i++)A[i][a]=y[i];
 }
 int t=0;while(t<pad&&weights[t])t++;
 assert(t==n);
 cerr<<n<<" orbit classes\n";
}
int mode;
void save(int peak,int score){
 cerr<<evaluations<<" ["<<mode<<"] peak "<<peak<<", loss "<<score<<"\n";
 ofstream out("best"+to_string(mode)+".txt");
 out<<peak<<" "<<mode<<"\n";
 for(int i=0;i<n;i++)out<<(sgn[i]<0);
 out<<'\n';
}
int main(int argc,char**argv){
  mode=atoi(argv[1]);init(mode);
  int rounds=atoi(argv[2]),steps=atoi(argv[3]);
  seed=atoll(argv[4]);
  for(int r=0;r<rounds;r++){
    C.fill(0);
    for(int i=0;i<n;i++){
       sgn[i]=pick(2)*2-1;
       for(int j=0;j<n;j++) C[j]+=sgn[i]*A[i][j];
    }
    int thresh=42+pick(7)*2, score=1000000000;
    double T0=400+pick(1600), Tmin=2+pick(40);
    double T=T0,scale=exp(log(Tmin/T0)/steps);
    for(int s=0;s<steps;s++){
      int j=pick(n),k=pick(n);
      if((rng()&1)||k==j)k=pad-1;
      Row &Hi=A[j], &Hj=A[k];
      int ca=-2*sgn[j], cb=-2*sgn[k];
      int16_t m=0;
      int loss=0;
      for(int i=0;i<pad;i++){
        int16_t t=C[i]+ca*Hi[i]+cb*Hj[i];temp[i]=t;
        int16_t z=abs(t);
        m=max(m,z);
        int16_t e=max<int>(0,z-thresh);
        loss+=e*e;
      }
      evaluations++;
      T*=scale;
      bool acc=loss<=score || (loss-score<22*T&&exp((score-loss)/T)*4294967296.0>rng());
      if(acc||m<=bestpeak){
        sgn[j]*=-1;sgn[k]*=-1;
        if(m<=bestpeak){
          int metric=0;
          for(int i=0;i<n;i++){int e=max(0,abs(temp[i])-52); metric+=e*e;}
          if(m<bestpeak||metric<bestscore){bestpeak=m; bestscore=metric;save(m,metric);}
        }
        if(acc){score=loss;C=temp;}
        else {sgn[j]*=-1;sgn[k]*=-1;}
      }
    }
  }
  cout<<"Mode "<<mode<<" evaluations "<<evaluations<<" best peak "<<bestpeak<<" loss "<<bestscore<<'\n';
}
