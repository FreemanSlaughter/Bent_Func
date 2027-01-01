#define main oldmain
#include "check_detplane1088.cpp"
#undef main
using A4=array<int,4>;
int rs(int slope){return slope>>4&3;}
void calc(int a,int b,int p,int c){
 int P[4]={0,a,b,a^b};A4 g[4]={};
 for(int i=0;i<4;i++)for(int q=0;q<4;q++){
 int v=9999;int h=p^P[i];
 for(int l=0;l<128;l++)if(rs(l)==q){
 U r=word[h]^Aff[l];
 v=min(v,7*wt(r)+(!r&&!zeroD(a,b)?56:0));
 }
 g[i][q]=v;
 }
 int Z[64][4][2];for(auto&u:Z)for(auto&v:u)fill(v,v+2,10000);
 U B=T[c];
 for(int i=0;i<128;i++)for(int k=0;k<128;k++){
 U R=word[a]^Aff[i],S=word[b]^Aff[k];
 for(U x:Aff){
 U D=x^word[p];int z=14*wt((R|S|D)^B);
 auto&v=Z[i&63][rs(k)][!R&&!D&&S==B];
 v=min(v,z);
 }}
 int base=7*(312+wt(T[c]));
 for(int k=0;k<8;k++){
 int K[4];for(int i=0;i<4;i++)K[i]=(k>>2)^__builtin_parity(k&i);
 int f[4][64][2];
 for(int i=1;i<4;i++)for(int j=0;j<64;j++){
 f[i][j][0]=f[i][j][1]=10000;
 for(int l:{j,j+64}){
 U A=T[c^i],r=word[P[i]]^Aff[l];
 int z=7*wt(r&~A)+5*wt(A&~r)+6*wt(A&(r^Aff[64*K[i]]));
 auto&v=f[i][j][r==A];v=min(v,z);
 }}
 int price0=base+6*wt(T[c])*(1-K[0]);
 map<array<int,14>,int> out;
 for(int i0=0;i0<64;i0++)for(int m0=0;m0<4;m0++)for(int exact=0;exact<2;exact++){
 int price=price0+Z[i0][m0][exact];
 if(price>3264)continue;
 for(int u=0;u<64;u++){
 int D=i0^u;int f1=min(f[1][u][0],f[1][u][1]);
 bool cancel=p==1?rs(D)==1:p==8?(D&2)&&!((D>>5)&1):false;
 int Fpair=!a&&!cancel?112:0;
 if(price+f1+Fpair>3264)continue;
 for(int v=0;v<4;v++)for(int w=0;w<4;w++)for(int eq=0;eq<4;eq++){
 int f2=10000,f3=10000;for(int s=0;s<16;s++){
 f2=min(f2,f[2][s+16*v][eq&1]);f3=min(f3,f[3][s+16*w][eq>>1]);}
 int z=price+f1+max(Fpair,f2+f3);
 if(z>3264)continue;
 for(int d=0;d<64;d++){
 int l=d&3,h=d>>2&3,r=d>>4, t=l^h^r^v^w^rs(u);
 int val=z+g[0][l]+g[1][h]+g[2][r]+g[3][t];
 // Two zero J radicals are needed to use the paired discrepancy floor.
 if(!a&&!p){
  if(l||h)continue; // a nonzero affine radical exceeds the allowance
  if(rs(D)!=1)val+=112;
 }
 if(val>3264)continue;
 array<int,14> group={rs(i0),m0, i0?1:0,exact,rs(D),rs(u),v,w,eq,l,h,r,t,cancel};
 auto&n=out[group];if(!n||n>val)n=val;
 }
 }}
 }
 for(auto [x,y]:out){
 assert(k==4);
 if(a==1){
   assert(p==0&&b==512&&x[9]==0&&x[10]==0&&x[11]==0&&y>=3200);
   if(x[4]!=1||(x[1]^x[6])!=2)continue;
   assert(c==0);
 }else{
   assert(a==0&&b==Q&&x[8]==3);
   if(p==8){assert(y>=3256);continue;}
   assert((p==0||p==1)&&x[9]==0&&x[10]==0&&x[11]==0&&x[12]==0&&x[4]==1);
   if(c){assert(y>=3256&&x[0]==0);if(!p)assert(x[3]);continue;}
   if(p==0){assert(x[3]&&y>=3240);continue;}
 }
 cout<<a<<" "<<p<<" "<<c<<" "<<k<<" ";for(auto z:x)cout<<z;cout<<" "<<y<<" "<<3264-y<<endl;}
 }}
int main(){init();for(int i=0;i<4;i++)T[i]=word[Q]^Aff[64+16*i];int a,b,p,c;set<array<int,4>> cases;string line;
 while(getline(cin,line)){int mode,off;string f,s;
 istringstream r(line);r>>mode>>off>>f>>s>>a>>b>>p>>c;
 if(!off)continue;
 assert((f=="022020"&&a==0&&b==Q&&(p==0||p==1||p==2||p==8||p==16||p==24))||(f=="111120"&&a==1&&b==512&&p==0));
 cases.insert({a,b,p,c});}
 assert(cases.size()==19);for(auto[a,b,p,c]:cases)calc(a,b,p,c);}
