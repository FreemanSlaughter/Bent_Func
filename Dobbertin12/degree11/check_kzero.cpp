// Inspect the spectra of all weight-46 representatives.
// Compile g++ -std=c++17 -O3 check_kzero.cpp -o kzero
#define main quartic8_original_main
#include "check_quartic8.cpp"
#undef main

// Each row records (split,d,b), the affine origin and eight basis columns.
// The signs must be those of 1+e3+e4 and q must have the polar of e2.
void check_symmetric(int sp,int d,int b,const int* signs){
  const int maps[6][12]={
    {0,64031,0,224,3,13,18,21,25,62,110,174},
    {0,1017824,16191,208,3,29,38,42,82,142,161,189},
    {1,33280,0,143,1,2,83,99,119,123,127,131},
    {1,33280,1,15,1,2,67,131,211,227,247,251},
    {1,819712,13088,3,1,2,95,111,115,131,207,247},
    {1,819712,13089,131,1,2,79,119,123,131,223,239}
  };
  for(auto& row:maps)if(sp==row[0] && d==row[1] && b==row[2]){
    bool seen[256]={};
    for(int x=0;x<256;x++){
      int y=row[3];
      for(int i=0;i<8;i++)if(x>>i&1)y^=row[4+i];
      assert(!seen[y]);
      seen[y]=true;
      assert((signs[y]<0)==(wt(x)<=2||wt(x)>=7));
    }
    for(int i=0;i<8;i++)for(int j=0;j<i;j++)assert(par(row[4+i]&sym(row[4+j])));
    return;
  }
  assert(false);
}

void inspect(int sp,int d,int b){
  prep(d);
  auto hits=scan(sp,b,46);
  assert(hits.size()==1&&hits.front().w==46);
  auto h=hits.front();
  int signs[2][256];
  for(int x=0;x<256;x++){
    int y=x&63,j=x>>6;
    int r=C(x)^((j&2)?(sp&&((y&3)==3)):0);
    for(int t=d;t;t^=lo(t)){
      int m=triples[__builtin_ctz(t)];
      r^=((y&m)==m);
    }
    int lin[]={h.a,h.b,h.c,h.a^h.b^h.c};
    int u=h.u^((j&1)?b:0);
    r^=(T[u][y]<0)^par(y&lin[j])^((h.k>>j)&1);
    signs[0][x]=1-2*r;
    signs[1][x]=1-2*(r^q(x));
  }
  check_symmetric(sp,d,b,signs[0]);
  int s[2]={};
  for(int i=0;i<2;i++)for(int a=0;a<256;a++){
    int w=0;
    for(int x=0;x<256;x++)w+=par(a&x)?-signs[i][x]:signs[i][x];
    if(!i&&!a)assert(w==164);
    s[i]+=abs(w);
  }
  assert(s[0]==2264&&s[1]==2624);
  cout<<"Weight-46 data "<<sp<<" "<<d<<" "<<b<<" absolute sums "<<s[0]<<" "<<s[1]<<"\n";
}

int main(){
 init();
 for(int i=0;i<15;i++)q6|=q(pairs[i])<<i;
 for(int i=0;i<32768;i++)wal[i]=32>>(rank2(i)/2);
 for(int i=0;i<32768;i++)score[i]=128-2*(wal[i]+wal[i^q6]);
 for(int v=1;v<256;v++){
   int a=lo(sym(v));vector<int> b;
   for(int i=1;i<256;i*=2)if(i!=a&&sym(i)!=a)
    b.push_back(i^(par(i&sym(v))?a:0));
   assert(b.size()==6);
   int c[14]={};
   for(int i=0;i<15;i++){
    int t=pairs[i],x=b[__builtin_ctz(t)],y=b[__builtin_ctz(t^lo(t))];
    assert((q6>>i&1)==par(sym(x)&y));
    for(int z:{0,x,y,x^y,v,v^x,v^y,v^x^y}){
      cols[v][20]^=C(z)<<i; cols[v][21]^=((z&131)==131)<<i;
      for(int j=0;j<20;j++)cols[v][j]^=((z&triples[j])==triples[j])<<i;
      for(int j=0;j<14;j++)c[j]^=((z&(64|pairs[j]))==(64|pairs[j]))<<i;
    }
   }
   for(int i=1;i<16384;i++)scores[v][i]=scores[v][i^lo(i)]^c[__builtin_ctz(i)];
 }
 for(int split=0;split<=1;split++){
  auto D=reps(split); cerr<<"A "<<split<<" orbits "<<D.size()<<endl;
  int count=0;
  assert(D.size()==(split?484:18));
  for(int d:D){
   int S[16384]={};
   for(int v=1;v<256;v++){
    int a=cols[v][20]^(split?cols[v][21]:0);
    for(int t=d;t;t^=lo(t))a^=cols[v][__builtin_ctz(t)];

    for(int i=0;i<16384;i++)S[i]+=score[a^scores[v][i]];
   }
   for(int i=0;i<16384;i++){
    if(S[i]<=2*46*210){inspect(split,d,i);count++;}
   }
  }
  cout<<"Split "<<split<<", candidates "<<count<<"\n";
  assert(count==(split?4:2));
 }

 return 0;
}
