// Maximum intersections with affine six-flats of three ten-variable words.
#include <bits/stdc++.h>
using namespace std;
int pw(int x){return (__builtin_popcount(x)+1)/2;}
int B(int x,int w){
 int m=w==464?pw(x)-1:w==520?pw(x&63)+pw((x>>6)&3)+pw(x>>8)-2:pw(x&15)+pw((x>>4)&15)-pw(x>>8);
 return ((m+9)&3)<2;
}
void fw(int *p,int n){
 for(int b=1;b<n;b*=2)for(int i=0;i<n;i+=2*b)for(int j=i;j<i+b;++j){
  int x=p[j],y=p[j+b];p[j]=x+y;p[j+b]=x-y;
 }
}
int H[3][1024],best[3]={},nt[3]={},w[3]={464,520,528};
long long nsub;
int main(int argc,char **argv){
 assert(argc==1||argc==2);
 ofstream out;
 if(argc==2){out.open(argv[1]);assert(out);}
 map<int,int> dist[3];
 for(int j=0;j<3;j++){
  for(int i=0;i<1024;i++)H[j][i]=B(i,w[j]);
  fw(H[j],1024);assert(H[j][0]==w[j]/2);
 }
 for(int k=15;k<1024;k++)if(__builtin_popcount(k)==4){
  vector<int> a[4];int m=0;
  for(int bit=1;bit<1024;bit*=2)if(k&bit){
   int low=(bit-1)&~k;
   for(int b=low;;b=(b-1)&low){a[m].push_back(bit+b);if(!b)break;}
   m++;
  }
  for(int p:a[0])for(int q:a[1])for(int r:a[2])for(int s:a[3]){
   int t[16]={0,p,q,p^q,r,p^r,q^r,p^q^r};
   for(int i=0;i<8;++i)t[8+i]=s^t[i];
   ++nsub;
   for(int j=0;j<3;j++){
    int a[16],sum=0;
    for(int l=0;l<16;l++)sum+=abs(a[l]=H[j][t[l]]);
    int threshold=j==0?65:(j==1?42:46);
    if(sum<16*min(best[j],threshold))continue;
    fw(a,16);
    for(int b=0;b<16;b++){
     int v=a[b];
     if(v>=16*threshold){
      dist[j][64-v/16]++;
      if(argc==2)out<<w[j]<<" "<<64-v/16<<" "<<p<<" "<<q<<" "<<r<<" "<<s<<" "<<b<<"\n";
     }
     assert(v%16==0);
     if(v>16*best[j])best[j]=v/16,nt[j]=0;
     if(v==16*best[j])nt[j]++;
    }
   }
  }
 }
 cout<<"four-dimensional direction spaces "<<nsub<<endl;
 for(int j=0;j<3;j++)cout<<w[j]<<" max intersection "<<best[j]<<" number "<<nt[j]<<endl;
 assert(nsub==53743987);
 assert(best[0]==42&&best[1]==56&&best[2]==50);
 assert(nt[0]==792&&nt[1]==1&&nt[2]==20);
 for(int j=1;j<3;j++)for(auto [d,n]:dist[j])
   cout<<w[j]<<" outside "<<d<<" number "<<n<<endl;
 assert((dist[1]==map<int,int>{{8,1},{16,42},{18,42},{22,560}}));
 assert((dist[2]==map<int,int>{{14,20},{16,25}}));
 if(argc==2){out.close();assert(out);}
}
