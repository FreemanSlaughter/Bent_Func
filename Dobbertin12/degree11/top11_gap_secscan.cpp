// Sections in the coset of each small section (top11_gap.md, the refined split of the cell (4,1)).  Method 1, with
// the polar scan of level8_scan.cpp.  Input: the output of level8_lift.py (lines "h e n monomials").  Argument: the
// weight cap.  For each line j and level t of Q (t=0: 136 points, t=1: 120 points) it prints every section of weight
// at most the cap in the coset of line j, one per line:
//     sec j t weight quad beta
// where the section is V_j+quad+beta.y (plus the better constant) restricted to the level Q=t, quad is a hexadecimal
// mask over the 28 monomials y_a y_b (a<b, in lexicographic order, bit 0 for y0y1) with the bit of y0y1 clear
// (quadratic parts modulo Q), and beta is the linear mask.
// Build: g++ -O3 -std=c++17 -march=native -I<degree11> top11_gap_secscan.cpp -o secscan
#define main level8_scan_main
#include "level8_scan.cpp"
#undef main
int PI[8][8];
long quad28(int pol){
 static const int fa[6]={0,0,1,0,1,2},fb[6]={1,2,2,3,3,3};   // pairs of m=3,5,6,9,10,12
 long q=0;
 for(int k=0;k<6;k++){
  if(pol>>k&1)q|=1L<<PI[fa[k]][fb[k]];
  if(pol>>(6+k)&1)q|=1L<<PI[4+fa[k]][4+fb[k]];
 }
 for(int j=0;j<4;j++)for(int i=0;i<4;i++)if(pol>>(12+4*j+i)&1)q|=1L<<PI[i][4+j];
 return q;
}
int main(int argc,char**argv){
 assert(argc==2);
 {int k=0;for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)PI[a][b]=k++;}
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
   long total=0;
   for(int pol:vals[t]){
    int f[256];
    for(int y=0;y<16;y++)for(int x=0;x<16;x++){
     int i=y*16+x;
     int sgn=s[pol&63][x]*s[pol>>6&63][y];
     sgn*=1-2*dot(x*0x1111,(pol>>12)&(((y&1)?15:0)|((y&2)?240:0)|((y&4)?3840:0)|((y&8)?61440:0)));
     f[i]=(Q(i)==t)*(1-2*V[i])*sgn;
    }
    fwt(f,256);
    long q=quad28(pol);
    assert(!(q&1));
    int size=t?120:136;
    for(int b=0;b<256;b++){int w=(size-abs(f[b]))/2; if(w<=capw){printf("sec %d %d %d %lx %d\n",j,t,w,q,b);total++;}}
   }
   printf("total %d %d %ld\n",j,t,total);
  }
 }
}
