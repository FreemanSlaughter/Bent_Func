// Joint zero class and paired corrections for full1088.md.
#include <bits/stdc++.h>
using namespace std;
using U=unsigned;
int wt(U x){return __builtin_popcount(x);}
U Aff[64],word[1024],T[8];
int W[1024][32],m[1024],offp[1024],r,q;
int rank2(int a){return m[a]==0?0:m[a]==8?1:2;}
int qt(int p){return 10*rank2(p)+rank2(p^q);}
const int Z=9999999;
struct Tbl{short low,prices[64];};
Tbl mul[8][1024][32][2];
void init(){
 for(int x=0;x<32;x++) {
 for(int i=0;i<64;i++)if(__builtin_parity(x&i)^(i>>5))Aff[i]|=1u<<x;
 for(int p=0;p<1024;p++){
 int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++,k++) if((p>>k&1)&&(x>>i&1)&&(x>>j&1))word[p]^=1u<<x;
 }}
 for(int p=0;p<1024;p++){
 m[p]=32;
 for(int i=0;i<32;i++){
 int a=wt(word[p]^Aff[i]); W[p][i]=min(a,32-a); if(m[p]>W[p][i]){m[p]=W[p][i];offp[p]=i;}
 }}
}

typedef array<int,8> Row;
int best[2][3][4][3][4]; // r,n category, K type, J0 kernel projected dimension, forced J affines count?

using V=array<array<short,32768>,4>;
map<U,V> table;
const V& get(U t){
 if(table.count(t))return table[t];
 auto& R=table[t];
 for(auto &l:R)l.fill(120);
 short f[32768],j[32768];int h[32768];
 for(int i=0;i<32768;i++){
 int a=i&31,b=i>>5&31,c=i>>10;
 h[i]=a==0&&b==0?0:a==0||b==0||a==b?1:2;
 f[i]=j[i]=32;
 for(int k=0;k<8;k++){
 U u=Aff[a+32*(k&1)]|Aff[b+16*(k&2)]|(word[q]^Aff[c+8*(k&4)]);
 f[i]=min<int>(f[i],wt(u^t));j[i]=min<int>(j[i],wt(u));
 }
 }
 for(int i=0;i<32768;i++){
 auto& g=R[h[i]];int c=j[i];
 for(int d=0;d<32768;d++)g[d]=min<int>(g[d],c+f[d^i]);
 if(h[i]==0)for(int d=0;d<32768;d++)R[3][d]=min<int>(R[3][d],max(16,c)+f[d^i]);
 }
 return R;
}
void special(int c,int b){
 for(int a=0;a<8;a++){
 if(r==1)T[a]=word[1]^Aff[(a^c)*4+32];
 else T[a]=word[129]^Aff[16*((a^c)&1)+32*(((a^c)&6)!=6)];
 }
 Row P;
 for(int a=0;a<8;a++)P[a]=__builtin_parity(a&b)*q;
 int portion[8][32][2],X[8][32][32],Y[8][32];
 auto &conv=get(T[0]);
 int axis[3]={};int count=0;for(int a=1;a<8;a++)if(!P[a]&&count<2)axis[count++]=a;else if(P[a])axis[2]=a;
 int base0=2*(1568+7*(88+wt(T[0]))+14*wt(T[0]))+12*0;
 int hslot=wt(T[0])==16?1:wt(T[0])<16?0:2;
 for(int a=1;a<8;a++){
 int p=P[a];
 for(int d=0;d<32;d++){
 int z0=Z,z1=Z;
 for(int l=0;l<32;l++){
 int lft=Z;
 for(int aa:{0,32}){
 U x=word[p]^Aff[l^d^aa];
 lft=min(lft,7*(wt(x&~T[0])-wt(x&T[0])));
 }
 int z=lft+7*W[p][l];
 if(!p&&l!=0)z1=min(z1,z);else z0=min(z0,z);
 }
 portion[a][d][0]=z0;portion[a][d][1]=z1;
 }
 }
 for(int k=0;k<32;k++)for(int t=0;t<16;t++){
 int base=base0+12*wt(T[0]&~Aff[k^32*(t>>3)]);
 int cls=k?2:t==8?0:1;
 int minable=base;
 for(int a=1;a<8;a++){
 U K=Aff[k^32*(__builtin_parity(t&a)^(t>>3))],active=T[a];
 int p=P[a],vmin=Z;
 int costs[32];
 for(int h=0;h<32;h++){
 int best=Z;
 for(int b:{0,32}){
 U x=word[p]^Aff[h^b];
 best=min(best,14*wt(~active&x)+10*wt(active&~x)+12*wt(active&(K^x)));
 }
 costs[h]=best;
 }
 for(int d=0;d<32;d++){
 int u0=Z,u1=Z,w=Z;
 for(int h=0;h<32;h++){
 int extra=14*W[p][h^d];
 int l=costs[h]+extra; w=min(w,costs[h]/2+extra);
 if(!p&&(h^d)!=0)u1=min(u1,l);else u0=min(u0,l);
 }
 Y[a][d]=w;X[a][d][0]=u0;X[a][d][1]=u1;
 vmin=min(vmin,min(u0+(r==2&&!p?56:0),u1)+min(portion[a][d][0],portion[a][d][1]));
 }
 minable+=vmin;
 }
 if(minable>6528)continue;
 int ax[3],ct=0;for(int a=1;a<8;a++)if(P[a]==0)ax[ct++]=a;
 for(int x=0;x<32;x++)for(int y=0;y<32;y++)for(int z=0;z<32;z++){
 Row d={0,x,y,x^y,z,x^z,y^z,x^y^z};
 int pr=base;
 for(int a=1;a<8;a++)pr+=P[a]?X[a][d[a]][0]+portion[a][d[a]][0]:min(X[a][d[a]][0]+(r==2?56:0),X[a][d[a]][1])+min(portion[a][d[a]][0],portion[a][d[a]][1]);
 if(pr>6528)continue;
 int qq=d[axis[0]]+32*d[axis[1]]+1024*d[axis[2]];
 int jQ=0,jY=0;
 for(int a=1;a<8;a++)if(P[a])jQ+=X[a][d[a]][0],jY+=Y[a][d[a]];
 for(int h=0;h<3;h++){
 int j=jQ+28*(conv[h][qq]-wt(T[0]));
 for(int g=0;g<8;g++){
 int v=base+j;
 int A=__builtin_popcount(g);
 for(int i=0;i<3;i++){
 int a=ax[i];v+=X[a][d[a]][g>>i&1]+((r==2&&!(g>>i&1))?56:0);
 }
 if((h<=1&&!A)||(!h&&A<=1)){
 int mn=(!h&&!A? (r==1?208:178):112);
 if(!h&&A==1&&r==1&&t==8&&!k)mn=128;
 if(!h&&!A&&r==1)v+=28*(conv[3][qq]-conv[0][qq]);
 v+=max({0,2*mn+56*m[q]-jQ,mn+jY-jQ});
 if(!h&&!A&&r==1&&v<=6528){
 int o=Z;for(int mode=0;mode<=1;mode++){
 int mn=mode==0?224:112;
 o=min(o,(mode==0?0:192)+max({jQ,2*mn+56*m[q],mn+jY}));}
 v+=o-max({jQ,416+56*m[q],208+jY});}

 }
 if(v<=6528){
   assert(r==1&&c==0&&!k&&t==8&&h==2&&!A);
   assert((x>>2)==1&&(y>>2)==2&&(z>>2)==4&&v==6368&&conv[h][qq]==28);
 }
 best[r-1][hslot][cls][h][A]=min(best[r-1][hslot][cls][h][A],v);
 }
 }
 }
 }
}
int main(){
 init();memset(best,0x3f,sizeof best);for(r=1;r<=2;r++){
 q=r==1?1:129;
 for(int c=0;c<8;c++)for(int b=1;b<8;b++)special(c,b);
 for(int i=0;i<3;i++)for(int k=0;k<3;k++)for(int h=0;h<3;h++)for(int a=0;a<4;a++){
 int v=best[r-1][i][k][h][a];if(v<=6528)cout<<r<<" "<<i<<" "<<k<<" "<<h<<" "<<a<<" "<<3264-v/2.<<endl;
 }
 }
}
