// Section moment comparison for balanced T at weight 580, class A. See balanced580.md.
// The floors are those of check_moments572.cpp: moment ranks and majority decoding on an
// eight-bit section D=A+K, with W=delta+(A+Q)K+Gamma(pol K) modulo cubics.
#define main cells_main
#include "check_cells532.cpp"
#undef main
map<int,vector<array<int,3>>> records;
// Weight of the word after removing a cubic by majority, exact up to fifteen errors, capped at 17.
int decode(b a){
 for(int d=3;d>=0;d--)for(int i=0;i<256;i++)if(wt(i)==d){
  b z=a;
  for(int m=i;m;m&=m-1){
   int k=m&-m;
   z^=((z>>k)&~X[k])^((z<<k)&X[k]);
  }
  if(z.count()>128)a^=X[i];
 }
 return min(17,int(a.count()));
}
// All 512 affine corrections of the polar g: (floor on wt pi_e, affine index, wt D_e), sorted.
int value(int g){
 if(records.count(g))return records[g][0][0];
 auto [a,h]=eval(g);
 vector<array<int,3>> opts;
 for(int i=0;i<512;i++){
  b p=a^Y[i&255];if(i&256)p.flip();
  b t=unit^((A^Q)&p)^h;
  int l=floor12(t);
  if(l<=15)l=max(l,floor22(t));
  if(l<=15)l=max(l,decode(t));
  opts.push_back({l,i,int((A^p).count())});
 }
 sort(opts.begin(),opts.end());
 records[g]=opts;
 return opts[0][0];
}
static const int LIM=20;
static map<pair<int,int>,long long> hist;
static long long total=0;
static void walk580(int t[],int j,int p,int h){
 if(j==4){
   total++;
   hist[{p,h}]++;
   return;
 }
 for(auto [w,i,v]:records[t[j]]){
   (void)i;
   if(w+p+(3-j)>LIM || (!j&&w>LIM/4))break;   // records are sorted by floor, every floor is odd
   walk580(t,j+1,p+w,h+v);
 }
}
int main(){
 init();setup();
 const int q=(1<<28)-1;
 // Representatives whose least floor is at most five, and the bound for a nonzero fourth part of V.
 set<int> minG;
 for(auto& v:orbs){
   int g=v[0];
   if(value(g)<=LIM/4)minG.insert(g);
   auto [a,h]=eval(g);
   for(int i=0;i<512;i++){
      b p=a^Y[i&255]; if(i&256)p.flip();
      b z=unit^((A^Q)&p)^h;
      int r=floor12(z),s=floor22(z);
      for(int m=6;m<=24;m++)assert(max({r,s-m,m-s+2})>3);
   }
 }
 assert((minG==set<int>{0,236470272,262042400}));
 // Polars of the sum of pair products on a five-set of the ten positions.
 set<int> rs;
 for(int m=0;m<1024;m++)if(wt(m)==5){
   int r=0;
   for(int a=0;a<8;a++)for(int d=0;d<a;d++){
     int x=(1<<a)|256,y=(1<<d)|256;
     if((__builtin_parity(x&m)&__builtin_parity(y&m))^__builtin_parity(x&y&m))r|=1<<id(a,d);
   }
   rs.insert(r);
 }
 assert(rs.size()==252);
 for(int r:rs)assert(rs.count(r^q));          // complementary five-sets differ by pol Q
 // Labels e=0..3 carry the polars p+e1 r+(L+M)q, with M the indicator of label t.
 // The section of least floor is placed first and its polar is a representative.
 for(int g:minG)for(int r:rs)for(int t=0;t<4;t++)for(int first=0;first<4;first++){
   int pol[4],tt[4],k=1;
   for(int e=0;e<4;e++)pol[e]=((e&1)?r:0)^(((e==3)!=(e==t))?q:0);
   tt[0]=g;
   for(int e=0;e<4;e++)if(e!=first)tt[k++]=g^pol[first]^pol[e];
   for(int e=0;e<4;e++)value(tt[e]);
   walk580(tt,0,0,0);
 }
 int least=INT_MAX;
 for(auto&[key,n]:hist){
   cout<<"floor sum "<<key.first<<" weight of D "<<key.second<<" records "<<n<<endl;
   assert(key.first>=12);
   least=min(least,22*key.first-key.second);
 }
 assert(hist.size()==3 && hist.count({12,232}) && hist.count({20,280}) && hist.count({20,344}));
 assert(total==22512 && least==32);
 cout<<"Class A: "<<total<<" records with floor sum at most "<<LIM
     <<", every floor sum is at least 12 and 22 wt pi - wt D is at least "<<least<<endl;
 // Control: the floors recognize the two section types of D=B, pi=E.
 assert(records[0][0][0]==1 && records[0][0][1]==0 && records[0][0][2]==46);
}
