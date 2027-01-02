// Enumerate all affine completions in the three-label pencil. See lowodd712.md.
#include<bits/stdc++.h>
using namespace std;
using V=vector<int>;
struct Word{int mask,sign,s;};
int val(int x,int g,int sg){return (__builtin_parity(x&g)?-sg:sg);}
struct Base{
 int F[512],W[512];
 vector<Word> opts;
 void init(const V&a){
  for(int x=0;x<512;x++){
   int b=(x%8==0);
   for(int g:a)b^=(x&g)==g;
   W[x]=F[x]=1-2*b;
  }
  for(int d=1;d<512;d*=2)for(int j=0;j<512;j+=2*d)for(int k=j;k<j+d;k++){
    int x=W[k],y=W[k+d];W[k]=x+y;W[k+d]=x-y;
  }
  bool done[1024]={};
  for(int j=0;j<1024;j++){
    if(done[j])continue;
    int m=j&511,s=j<512?1:-1;
    if(W[m]*s>128)continue;
    opts.push_back({m,s,W[m]*s});
    for(int y=0;y<512;y+=8){
     int g=F[0]*F[y]*val(y,m,s);
     int z=g<0?512:0;
     for(int i=1;i<512;i*=2)if(F[0]*F[y]*F[i]*F[i^y]<0)z+=i;
     done[z^m]=1;
    }
  }
 }
};
int main(){
 int id,n,d;uint64_t count=0,total=0;
 map<tuple<int,int,int>,int> hist;
 while(cin>>id>>n>>d){
   V a(n),b(d);for(int&t:a)cin>>t;for(int&t:b)cin>>t;
   V c=a;c.insert(c.end(),b.begin(),b.end());
   Base A,B,C;A.init(a);B.init(b);C.init(c);
   for(Word i:A.opts)for(Word j:B.opts)for(Word k:C.opts){
      total++;
      int h=i.s+j.s+k.s;
      int w=(2048-384-h)/2;
      if(w<712||w>952||w%16!=8)continue;
      int peak=max({abs(384+2*i.s-h),abs(384+2*j.s-h),abs(384+2*k.s-h)});
      for(int z=1;z<512;z++){
          int t=(z<8?-128:0),x=i.sign*A.W[i.mask^z],y=j.sign*B.W[j.mask^z],u=k.sign*C.W[k.mask^z];
          peak=max({peak,abs(t+x)+abs(y+u),abs(t-x)+abs(y-u)});
      }
      int m=(2*w-peak)/4;
      if(m<256)continue;
      count++;
      hist[{w,m,8*id+((i.mask^j.mask^k.mask)&7)}]++;
      if(m>=288)continue;
      cout<<w<<' '<<m<<' '<<id<<' '<<i.mask<<' '<<i.sign<<' '<<j.mask<<' '<<j.sign<<' '<<k.mask<<' '<<k.sign<<'\n';
   }
 }
 ofstream file("histogram");
 for(auto [t,n]:hist){auto [w,m,z]=t; file<<w<<' '<<m<<' '<<z<<' '<<n<<'\n';}
 cout.flush();assert(cin.eof()&&cout&&file);
 cerr<<"total "<<total<<' '<<count<<'\n';
}
