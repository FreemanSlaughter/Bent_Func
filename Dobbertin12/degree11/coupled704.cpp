// Derivative and exterior ranks for each nonzero coupling. See common704.md.
#include<bits/stdc++.h>
using namespace std;using U=unsigned __int128;
int pc(int i){return __builtin_popcount(i);}
int par(int i){return pc(i)&1;}
template<class T> int rk(T *v,int n){
  T b[130]={}; int d=0;
  for(int i=0;i<n;i++)
  for(T x=v[i];x;){
    int j=uint64_t(x)?__builtin_ctzll(x):64+__builtin_ctzll(U(x)>>64);
    if(!b[j]){b[j]=x;d++;break;}x^=b[j];
  }return d;
}
int pairbit(int s){int i=__builtin_ctz(s),j=__builtin_ctz(s&(s-1));return j*(j-1)/2+i;}
int main(){
 string line;
 int id=-1;
 while(getline(cin,line)){
    id++;istringstream in(line);int d;in>>d;if(d!=10)continue;
    int T[1024]={};
    for(int m;in>>m;)for(int x=0;x<1024;x++)T[x]^=(x&m)==m;
    int half[1024]={},polar[1024][10]={};
    for(int h=0;h<1024;h++){
        auto f=[&](int x){return T[x]^T[x^h];};
        for(int i=0;i<10;i++)for(int j=0;j<10;j++)polar[h][i]|=(f(0)^f(1<<i)^f(1<<j)^f((1<<i)^(1<<j)))<<j;
        int image[1024]={},n=1;
        for(int i=0;i<10;i++)for(int j=0;j<(1<<i);j++)image[j+(1<<i)]=image[j]^polar[h][i];
        bool used[1024]={};for(int j:image)used[j]=true;
        int r=__builtin_ctz(count(used,used+1024,true));assert(!(r%2));
        // Restriction drops the rank by two exactly for normals in the polar image.
        for(int a=1;a<1024;a++)if(!par(a&h))half[a]+=512>>(r/2-used[a]);
    }
    assert(accumulate(T,T+1024,0)==352);
    for(int a=1;a<1024;a++){
      int p=a&-a;
      int t[512]={},w=0;
      for(int y=0;y<512;y++){int z=(y&(p-1))|((y&-p)<<1);w+=t[y]=T[z^(par(a&z)*p)];}
      int mu=256;
      while(mu>=4&&(512-2*mu+8)*(512-2*mu+8)<=half[a])mu-=4;
      mu+=(w+8-mu%8)%8;
      for(int i=1;i<512;i*=2)for(int x=0;x<512;x++)if(x&i)t[x]^=t[x^i];
      assert(144<=w&&w<=208);
      vector<int>m;
      for(int x=0;x<512;x++)if(t[x]&&pc(x)>=3){
       assert(pc(x)==3);m.push_back(x);
      }
      U d2[9]={};
      for(int x:m)for(int y:m)if(x<y&&!(x&y)){
        int v=511^x^y;
        for(int j=0;j<9;j++)if(v>>j&1)d2[j]^=U(1)<<pairbit(v^(1<<j));
      }
      int u=rk(d2,9);
      cout<<id<<" "<<a<<" "<<w<<" "<<mu<<" "<<u<<'\n';
    }
 }
}
