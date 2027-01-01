#include "phase576bounds.cpp"
// Evaluate a list of fourth parts on nine bits against four phase squares.
// Each form is supplied as the length followed by that many monomial masks.
extern "C" int jointfloor(int n,int *raw){
 auto read=[&](){
   U a=0; int m=*raw++;
   while(m--){int j=*raw++; assert(j>=0&&j<512&&__builtin_popcount(j)==4);a^=H(j);}
   return a;
 };
 U g[4];for(U &v:g)v=read();
 int best=4096;
 while(n--){U a=read();int b=low(a);for(U v:g)b+=low(a^v);best=min(best,b);}
 return best;
}
int main(int argc,char**argv){
 ios_base::sync_with_stdio(false);cin.tie(nullptr);
 int dim,n;vector<int> cubic;
 ifstream base(argv[1]);base>>dim>>n;
 int z[4][9]={};
 for(int i=0;i<n;i++){int m;base>>m;assert(__builtin_popcount(m)==3);int r=m>>2,k=__builtin_ctz(r),j=__builtin_ctz(r^(1<<k));for(int l=0;l<4;l++)if(m&l)z[l][j]^=1<<k,z[l][k]^=1<<j;}
 int x[45];for(int i=0;i<9;i++){x[i]=4<<i;for(int j=0;j<4;j++)x[i+9*j+9]=z[j][i];}
 int ct=0,good=0,u=0,w=0,pp=0,vmax=0,npr=0;string line;
 int X[65]={};int vs[9];
 while(getline(cin,line)){
  ++ct;int k;L g;
  istringstream in(line);in>>k>>g;fill(vs,vs+9,0);
  int l=0;char c;while(in.peek()!=':'){assert(in.good()&&l<3);in>>vs[l++];}
  in>>c;int f[2048],i=0;
  int cv[129]={};
  while(in.peek()!=':'){int t,n;in>>t>>c>>n;assert(in&&c=='.'&&1<=t&&t<=128&&n>0&&i+n<=2048);fill(f+i,f+i+n,t);i+=n;cv[t]=n;}
  fill(f+i,f+2048,0);
  int cnt[4];in>>c;for(int j=0;j<4;j++){in>>c;cnt[j]=c-'0';}
  forms(1,k,dim,g,x,vs,cnt,X);
  int minA=999,maxB=0,maxC=0;
  bool pair=dim+l+2*k<11 && cv[4]==1024;
  int s=0;for(int b=0;b<1165;b++)s+=f[b];
  int j=0;
  for(int d=282;d<700;d+=2){
    int e=s/2-128-4*d;s+=f[1024+d/2];
    if(e<144)break;
    while(j<=62&&X[j]>e)j++;
    if(j>62)break;
    int b=(d-281)*4/3;
    if(pair)b=min(b,(6168-9*144)/30);
    if(b<2*j)continue;
    minA=min(minA,2*j);maxB=max(maxB,b);maxC=max(maxC,e);
  }
  if(minA>128)continue;
  ++good;vmax=max(maxC,vmax);
  if(cv[4]!=1024)u++;
  if(*min_element(cnt,cnt+4)<3)w++;
  if(dim+l+2*k<11)pp++;
  cout<<line<<" "<<minA<<" "<<maxB<<" "<<maxC<<'\n';
 }
 cerr<<"total "<<ct<<" good "<<good<<" misc "<<u<<" small "<<w<<" unused "<<pp<<" max "<<vmax<<endl;
}
