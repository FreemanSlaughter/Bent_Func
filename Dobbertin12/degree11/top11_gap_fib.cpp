// Sections in the coset of a small section (top11_gap.md, the cell (4,1)).  Method 1, with the polar scan of
// level8_scan.cpp.  Input: the output of level8_lift.py (lines "h e n monomials").  Argument: the weight cap.
// For each line and each level t of Q (t=0: 136 points, t=1: 120 points) it lists how many pairs (quadratic
// part modulo Q, affine correction) give a section of each weight <= cap in the coset of that line.
// Build: g++ -O3 -std=c++17 -march=native -I<degree11> top11_gap_fib.cpp -o fib
#define main level8_scan_main
#include "level8_scan.cpp"
#undef main
int main(int argc,char**argv){
 assert(argc==2);
 for(int i=0;i<16;i++){
  int k=0;
  for(int m=1;m<16;m++)if(__builtin_popcount(m)==2){P[i]|=((i&m)==m)<<k;k++;}
  for(int a=0;a<64;a++)s[a][i]=1-2*dot(P[i],a);
 }
 int capw=atoi(argv[1]);
 int j=0,h,e,n;
 while(cin>>h>>e>>n){
  j++;
  for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  cap=capw;
  for(int t=0;t<2;t++){
   count0=0;scan(t);
   map<int,long> cnt;
   for(int pol:vals[t]){
    int f[256];
    for(int y=0;y<16;y++)for(int x=0;x<16;x++){
     int i=y*16+x;
     int sgn=s[pol&63][x]*s[pol>>6&63][y];
     sgn*=1-2*dot(x*0x1111,(pol>>12)&(((y&1)?15:0)|((y&2)?240:0)|((y&4)?3840:0)|((y&8)?61440:0)));
     f[i]=(Q(i)==t)*(1-2*V[i])*sgn;
    }
    fwt(f,256);
    int size=t?120:136;
    for(int i=0;i<256;i++){int w=(size-abs(f[i]))/2; if(w<=capw)cnt[w]++;}
   }
   cout<<"line "<<j<<" h "<<h<<" e "<<e<<" level "<<t<<" sections of weight <="<<capw<<":";
   for(auto [w,c]:cnt)cout<<" "<<w<<"@"<<c;
   cout<<endl;
  }
 }
}
