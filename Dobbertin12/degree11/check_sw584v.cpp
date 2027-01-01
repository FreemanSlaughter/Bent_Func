// Class I at weight 584, m=512, n=528, u=496, and W' at least 28.
// Reads the orbit representatives printed by check_masks584v.py.
// Adapted from check_sw576.cpp.  Standard C++17.  Keep assertions enabled.
#include <bits/stdc++.h>
using namespace std;
using A=array<int,128>;using AC=array<A,4>;
const int NORMAL=30, CAP=62, ROOM=152*528+63232-112*584-16*512-96*496-192*28;
int bit(int x){return __builtin_parity(x);}
int wt(int x){return __builtin_popcount(x);}
template<class T> void fw(T &a){
 for(int h=1;h<(int)a.size();h*=2)for(int i=0;i<(int)a.size();i+=2*h)for(int j=i;j<i+h;j++){
 int x=a[j],y=a[j+h];a[j]=x+y;a[j+h]=x-y;}
}
int mon[128];
int overall=1<<30;
void test(int mask,int b){
 vector<int> flat[4];AC in,out;
 int size=0,sup=0;
 for(int e=0;e<4;e++){
  for(int x=0;x<1024;x++){
   int L=x&1&(1^wt(x&NORMAL));
   if(e!=(x&1)+2*(wt(x&NORMAL)&1) || (L^bit(x&mask)^b))continue;
   flat[e].push_back(x);
  }
  assert(flat[e].size()==128);
  for(int j=0;j<128;j++){
   int x=flat[e][j],g=(wt(x)+1)/2-1,Q=(g&1)^1,B=(g&3)==0||(g&3)==3;
   in[e][j]=(1-Q)*(1-2*B);out[e][j]=Q*(1-2*B);
   size+=1-Q;sup+=Q;
   for(int k=0;k<128;k++)assert((flat[e][j]^flat[e][j^k])==(flat[0][0]^flat[0][k]));
  }
 }
 // The four offsets are affinely independent modulo the common direction space.
 {
  int o=flat[0][0]^flat[1][0]^flat[2][0]^flat[3][0];bool inside=false;
  for(int k=0;k<128;k++)inside|=(flat[0][0]^flat[0][k])==o;
  assert(!inside);
 }
 assert(size>2*CAP);
 long long comb=0,ct=0;int best=1<<30,mink=999;
 for(int g=0;g<(1<<21);g++){
  A w;for(int j=0;j<128;j++)w[j]=1-2*bit(mon[j]&g);
  AC a=in;
  int lo=0,h[4];
  for(int i=0;i<4;i++){
    for(int j=0;j<128;j++)a[i][j]*=w[j];fw(a[i]);
    int z=0;for(int u:a[i])z=max(z,abs(u));
    h[i]=z;lo+=z;
  }
  lo=(size-lo)/2;mink=min(mink,lo);if(lo>CAP)continue;
  ct++;
  AC t=out;
  vector<pair<int,int>> c[4];
  for(int i=0;i<4;i++){
    for(int j=0;j<128;j++){t[i][j]*=w[j];int d=(h[i]-abs(a[i][j]))/2;if(d+lo<=CAP)c[i].emplace_back(d,j);}
    fw(t[i]);sort(c[i].begin(),c[i].end());
  }
  for(auto [d0,i]:c[0]){
   for(auto [d1,j]:c[1]){if(lo+d0+d1>CAP)break;
    for(auto [d2,k]:c[2]){if(lo+d0+d1+d2>CAP)break;
     for(auto [d3,l]:c[3]){
      int cost=lo+d0+d1+d2+d3;if(cost>CAP)break;
      comb++;
      int de=64*sup;
      for(int z=0;z<128;z++){
       int v=t[0][z^i],w=t[1][z^j],x=t[2][z^k],y=t[3][z^l];
       for(int h1:{v+w,v-w})for(int h2:{x+y,x-y})de-=4*(max(0,abs(h1+h2)-16)+max(0,abs(h1-h2)-16));
      }
      assert(de>=1024);
      best=min(best,max(224*(cost+8),12672+32*(cost+8))+de);
     }
    }
   }
  }
 }
 assert(sup==256 && size==256 && best>ROOM);
 overall=min(overall,best);
 cout<<"mask "<<mask<<" constant "<<b<<" least k "<<mink<<" quadratic parts "<<ct<<" slope choices "<<comb
     <<" least left side "<<(comb?best:-1)<<endl;
}

int main(){
 assert(ROOM==16896 && (ROOM-1024)/224-8==CAP);
 int ia=0;for(int i=0;i<128;i++)if(wt(i)==2){
  for(int j=0;j<128;j++)mon[j]|=((i&j)==i)<<ia;
  ia++;}
 assert(ia==21);
 int mask,b,count=0;
 while(cin>>mask>>b){test(mask,b);count++;}
 assert(count==23);
 cout<<"masks "<<count<<" room "<<ROOM<<" least left side "<<overall<<endl;
}
