// For every record of the level-gap enumeration of fixedrad_end.md (files valid and g<j><b> made by
// level8_support, level8_lift.py, level8_scan and level8_glue), recompute the signed indicator of
// the active level T'=1 times (-1)^K, its unnormalized ten-bit Walsh transform W, and the absolute sum
// L1 = sum |W|.  Prints the largest L1 for each (n', h).  Built like level8_test.cpp.
#define main ignore
#include "level8_scan.cpp"
#undef main
int Vt(int x,int y,int pol,int A,int z){
   int sgn=s[pol&63][x]*s[pol>>6&63][y];
   sgn*=1-2*dot(x*0x1111,(pol>>12)&(((y&1)?15:0)|((y&2)?240:0)|((y&4)?3840:0)|((y&8)?61440:0)));
   return (((sgn<0)^dot(A,x+16*y+256))^z);
}
int main(){
 for(int i=0;i<16;i++){
  int k=0;
  for(int m=1;m<16;m++)if(__builtin_popcount(m)==2){P[i]|=((i&m)==m)<<k;k++;}
  for(int a=0;a<64;a++)s[a][i]=1-2*dot(P[i],a);
 }
 map<pair<int,int>,long> maxL1,minL1,count; map<tuple<int,int,long>,int> dist;
 int j=0,h,e,n;while(cin>>h>>e>>n){
  j++;for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  for(int b=0;b<=1;b++){
   ifstream src("g"+to_string(j)+to_string(b));int y[4]={e},pol[4]={},r[4]={},w;
   assert(src);
   while(src>>w>>y[1]>>pol[1]>>r[1]>>y[2]>>pol[2]>>r[2]>>y[3]>>pol[3]>>r[3]){
    int W[1024],size=0,wt=0;
    for(int i=0;i<1024;i++){
     int k=i/256,t=i%256,u=Q(t)^y[k];
     int v=V[t]^Vt(t%16,t/16,pol[k],r[k],(k==3)*u);
     wt+=v*(1-u);
     W[i]=u*(1-2*v);size+=u;
    }
    assert(wt==w && size==496+32*b);
    long sq=0; for(int i:W) sq+=(long)i*i;      // before the transform: sq = size
    assert(sq==size);
    fwt(W,1024);
    long L1=0,L2=0; for(int i:W){L1+=abs(i);L2+=(long)i*i;}
    assert(L2==1024L*size);                      // Parseval, a check of the transform
    auto key=make_pair(size,w);
    if(!count[key]||L1>maxL1[key])maxL1[key]=L1;
    if(!count[key]||L1<minL1[key])minL1[key]=L1;
    count[key]++; dist[{size,w,L1}]++;
   }
  }
 }
 assert(j==4);
 for(auto&[key,c]:count) cout<<"n' "<<key.first<<" h "<<key.second<<" records "<<c<<" L1 min "<<minL1[key]<<" max "<<maxL1[key]<<endl;
 for(auto&[key,c]:dist){auto[s1,w1,l]=key; cout<<"  n' "<<s1<<" h "<<w1<<" L1 "<<l<<" count "<<c<<endl;}
}
