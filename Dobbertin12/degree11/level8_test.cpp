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
 map<tuple<int,int,int>,int> totals;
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
    fwt(W,1024);
    int peak=0;
    for(int i:W)peak=max(peak,abs(i));
    assert(w+(size-peak)/2<=272);
    totals[{size,w,peak}]++;
   }
  }
 }
 assert(j==4 && totals.size()==3);
 assert((totals[{496,66,164}]==264));
 assert((totals[{496,86,148}]==43578));
 assert((totals[{528,82,148}]==48779));
 for(auto &[key,count]:totals){
  auto [size,w,peak]=key;
  cout<<"n "<<size<<" h "<<w<<" peak "<<peak<<" count "<<count<<endl;
 }
}
