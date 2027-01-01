#include<bits/stdc++.h>
using namespace std;
namespace auxiliary{

int rank8(array<int,8> V){
 int c=0;for(int x=0;x<8;x++)if(V[x]){
  c++;
  int a=V[x]&-V[x];
  for(int y=x+1;y<8;y++)if(V[y]&a)V[y]^=V[x];
 }
 return c/2;
}
int rev(int x){return (x>>4)^((x&15)<<4);}
using M=array<int,8>;
M t,p;
M add(M a,M b){for(int i=0;i<8;i++)a[i]^=b[i];return a;}
int P[256];
int dataX[45][45][45];
void go(){
 int tr=0;
 for(int j=0;j<4;j++)tr^=(p[j]>>(j+4))&1;
 int r=rank8(p)*10+rank8(add(p,t));
 for(int a=1;a<256;a++)P[a]=P[a&(a-1)]^p[__builtin_ctz(a)]^tr*rev(a&-a);
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++)if((a^b)>b){
   M z;for(int i=0;i<8;i++)z[i]=(a>>i&1?b:0)^(b>>i&1?a:0);
   int v=14-__builtin_parity(a&rev(b));
   int w=rank8(add(p,z))*10+rank8(add(add(p,z),t));
   int x=P[rev(a)],y=P[rev(b)];int d=!x&&!y?0:!x||!y||x==y?2:__builtin_parity(x&rev(b))?3:4;
   dataX[v][r][w]=min(dataX[v][r][w],d);
 }
}
void gen(int n,int b){
 if(!n){go();return;}
 for(int k=1;k<=n;k++)for(int a=0;a<(1<<k);a++){
  for(int j=0;j<k;j++)p[b+j]=((j==k-1?a:1<<(j+1))<<(b+4));
  for(int j=0;j<4;j++){p[4+j]=0;for(int i=0;i<4;i++)p[4+j]^=((p[i]>>(4+j))&1)<<i;}
  gen(n-k,b+k);
 }
}
void ginit(){
 for(int i=0;i<8;i++)t[i]=rev(1<<i);memset(dataX,1,sizeof(dataX));gen(4,0);
 for(int e=13;e<=14;e++)for(int p=0;p<45;p++)for(int q=p;q<45;q++)if(dataX[e][p][q]<10){
 assert(dataX[e][p][q]==dataX[e][q][p]);
 }
}
}
#include<bits/stdc++.h>
using namespace std;
int i[8],k[8],C=6256,ct;
struct R{int x,y;};
vector<R>A;
int m(int i){return 128-(128>>i);}
int tr(int a){return i[a]+k[a]==4?i[a]%2:min(i[a],k[a])==1?0:-1;}
bool tri(int x,int y,int z){return x+y+z>=2*max({x,y,z});}
int c(int a){return i[a]*10+k[a];}
int G[45][45][45];
int dual(int a,int b,int d){
 int e[]={a,b,d};int v=0;
 for(int r=0;r<3;r++){
  int p=e[r],q=e[(r+1)%3],t=e[(r+2)%3];
  if(p/10==1)v=max(v,G[p][q][t]);
 }
 return v;
}
int pairJ(int a,int b,int d){
 int r[]={c(a),c(b),c(d)};sort(r,r+3);
 int j=(m(i[a])+m(i[b])+m(i[d]))/4;
 if(r[0]/10==1&&r[1]/10==1)j=r[2]/10==1?64:65;
 int pat=r[0]*10000+r[1]*100+r[2];
 if(pat==133140||pat==133141||pat==144141)j+=3;
 if(pat==144041)j+=4;
 if(pat==143131||pat==142223)j+=2;
 if(r[0]/10==1)j=max(j,(m(i[a])+m(i[b])+m(i[d]))/4+dual(c(a),c(b),c(d)));
 return j;
}
int twist(int a){
 int t[][5]={{0,0,0,0,46},{0,0,0,32,32},{0,0,30,36,38},{0,32,36,40,42},{46,32,38,42,44}};
 return t[i[a]][k[a]];
}
int root(int n,int r=128){int a=sqrt(n*r*r);while(a*a<n*r*r)a++;return a;}
map<string,int> counts,mini,maxj;
int rankdim(int a,int b,int c){return 2-__builtin_ctz(1+!a+!b+!c);}

const int prices[][10]={
 {0,128,0,128,0,1024,0,0,0,0},
 {0,128,0,256,0,1024,0,0,0,0},
 {0,128,256,128,0,512,0,0,0,0},
 {0,256,0,256,0,1024,0,0,0,0},
 {0,256,0,512,0,1024,0,0,0,0},
 {0,512,0,512,0,1024,0,0,0,0},
 {60,0,128,512,64,0,0,0,0,0},
 {60,512,128,0,0,0,64,0,0,0},
 {64,128,128,256,0,0,0,0,0,0},
 {64,256,128,256,0,0,0,0,0,0},
 {64,512,128,512,0,0,0,0,0,0},
 {64,512,256,512,0,0,0,0,0,0},
 {76,256,192,0,-64,-32,-64,256,512,256},
 {80,512,128,512,-128,-32,128,256,0,0},
 {80,512,128,512,-128,0,-128,0,1024,0},
 {80,512,128,512,0,-32,-128,0,0,256},
 {96,256,128,256,-128,-64,0,256,0,0},
 {96,256,128,256,-128,0,-128,0,512,0},
 {96,256,128,256,0,-64,-128,0,0,256},
};
int lp(int a,int b,int z,int bit){
 int n[]={0,a,b,z};
 int best=1000000;
 for(auto &price:prices){
  int worst=-INT_MAX;
  for(int d=0;d<81;d++){
   int v[4],g=d,sum=0,r=0;
   bool ok=true;
   for(int t=0;t<4;t++){
    int x=((t&1)^bit)?k[4+t]:i[4+t];
    int y=g%3-1;g/=3;
    if(!y&&x==4)ok=false;
    v[t]=y*(256>>x);sum+=v[t];
    r+=price[t]*(v[t]*v[t]/256);
   }
   if(!ok)continue;
   int h=4;
   for(int x=0;x<4;x++)for(int y=x+1;y<4;y++)r+=price[h++]*(v[x]*v[y]/256);
   worst=max(worst,64*abs(sum)-r);
  }
  int cost=worst*256;
  for(int x=0;x<4;x++)cost+=price[x]*256;
  int h=4;
  for(int x=0;x<4;x++)for(int y=x+1;y<4;y++)cost+=price[h++]*(256-2*n[x^y]);
  best=min(best,(cost+511)/512);
 }
 return best;
}
void test(int j,int sm){
 j=max(j,sm/8);
 int r=0;for(int a=0;a<8;a++)r+=i[a]==0;
 r=3-__builtin_ctz(r);
 if(c(1)>c(3))return;
 for(int m=1;m<4;m++)if(c(4+m)<c(4))return;
 ct++;
 int t1=0,t2=0,d=rankdim(k[1],i[2],k[3]);
 for(int a=4;a<8;a++){
   t1+=1<<((a&1)?k[a]:i[a]);
   t2+=1<<((a&1)?i[a]:k[a]);
 }
 if(r<2)return;
 for(int a:{m(k[1]),128,256-m(k[1])})for(int b:{m(i[2]),128,256-m(i[2])})for(int z:{m(k[3]),128,256-m(k[3])}){
 if((k[1]==4&&a==128)||(i[2]==4&&b==128)||(k[3]==4&&z==128))continue;
 if(!tri(a,b,z))continue;
 int h=(a+b+z)/2,s=256-h,u=h-b,v=h-a,w=h-z;
 if(s<0)continue;
 int base=56*j+14*h+max(0,16*u-root(u))+max(0,18*v-root(v,256))+max(0,18*w-root(w,256));
 if(base>C)continue;
 int bsum=min(root(s),32*t1)+min(root(s),32*t2);
 int e=s==256?twist(4):0;
 if(s==128&&!d)e=8;
 if(s==192)e=12;
 int l=rankdim(i[1],i[2],i[3]);
 if(r==l){
    int u=10*k[1]+i[1],v=c(2),w=10*k[3]+i[3];
    if(a==64)e=max(e,G[u][v][w]);
    if(b==64)e=max(e,G[v][w][u]);
    if(z==64)e=max(e,G[w][u][v]);
 }
 int p=base+max({28*e,28*e+18*s-root(s,256),(7*(18*s-bsum))/9,18*s-bsum-8*s});

 int pp[]={k[1],i[2],k[3]};sort(pp,pp+3);
 int pc=0;
 if(pp[0]&&pp[2]>=3)pc=(pp[0]==1&&pp[1]==3&&pp[2]==3)?16:24;

 if(pp[2]==2&&pp[0]==1&&pp[1]==2&&i[1]==2&&k[1]==2&&i[3]==2&&k[3]==2)pc=16;
 p+=12*pc;

 if(p>C)continue;
 if(!i[1]||!i[3]){
 // |W|/2+(|W|/2-8)+ <= 8/3 + (3/128) |W|^2, continuous upper tangent
 int charge=max(0,18*u-(2048+18*u+2)/3);
 p+=charge-max(0,16*u-root(u));
 }
 if(pp[2]==4&&pp[0]>=2)p+=12*6;
 if(l==2&&r==2){
  int m2=min(bsum,lp(a,b,z,0)+lp(a,b,z,1));
  p+=max({28*e,28*e+18*s-root(s,256),(7*(18*s-m2))/9,18*s-m2-8*s})
       -max({28*e,28*e+18*s-root(s,256),(7*(18*s-bsum))/9,18*s-bsum-8*s});
 }
 if(p>C)continue;


 string y=to_string(r)+to_string(l)+to_string(d);

 string pattern;
 if(r==3){for(int a=1;a<=7;a++)pattern+=char('0'+i[a]);sort(pattern.begin(),pattern.end());y+="-"+pattern;}
 if(r==2&&d==1)y+=b?"-affine":"-zero";
 counts[y]++;
 maxj[y]=max(maxj[y],56*j+C-p);
 if(r==2&&d==1&&b){
   assert(b==128&&i[2]==0&&56*j+C-p<56*80&&C-p<252);
   if(i[1]==1)assert(56*j+C-p<56*68);
   if(k[1]!=1)continue;
 }
 if(r==3&&pattern[3]=='1'){
  assert(56*j+C-p<56*(pattern=="1111111"?67:70));
  continue;
 }
 if(r==2&&d==1&&!b){cout<<"R0 "<<c(1)<<" "<<c(4)<<" "<<c(5)<<" "<<a<<" "<<j<<"\n";continue;}
 cout<<y<<" "<<p<<" "<<j<<" "<<a<<" "<<b<<" "<<z<<" "<<s<<" "<<u<<" ";for(int a=1;a<8;a++)cout<<c(a)<<" ";cout<<"\n";
 }
}
void rec(int at,int j,int sm){
 if(at==8){test(j,sm);return;}
 for(auto a:A){
 i[at]=a.x;k[at]=a.y;
 int jj=max(j,vector<int>{46,56,58,k[at]==1?60:62,k[at]?66:70}[a.x]);
 bool ok=1;
 for(int u=1;u<at;u++)if((u^at)<u){
    int v=u^at;
    if(!tri(i[u],i[v],a.x)||!tri(k[u],k[v],a.x)||!tri(k[u],i[v],a.y)||!tri(i[u],k[v],a.y))ok=0;
    if(min({tr(u),tr(v),tr(at)})>=0&&(tr(u)+tr(v)+tr(at))%2)ok=0;
    jj=max(jj,pairJ(u,v,at));
    for(int mask:{3,5,6}){
       int a=mask&1?k[u]*10+i[u]:c(u),b=mask&2?k[v]*10+i[v]:c(v),d=mask&4?k[at]*10+i[at]:c(at);
       if(dual(a,b,d)>50)ok=0;
    }
 }
 if(!ok)continue;
 if(at==3&&c(1)>c(3))continue;
 if(at>4&&c(at)<c(4))continue;
 if(at>=3&&56*max(jj,(sm+m(a.x))/8)+7*(m(k[1])+m(i[2])+m(k[3]))>C)continue;
 rec(at+1,jj,sm+m(a.x));
 }
}
int main(){
 memset(G,1,sizeof G);
 auxiliary::ginit();memcpy(G,auxiliary::dataX,sizeof G);
 k[0]=4;
 for(int a=0;a<=4;a++)for(int b=4-a;b<=4;b++)A.push_back({a,b});
 rec(1,46,0);
 for(auto [k,v]:counts)cout<<k<<" "<<v<<" ceiling times 56 "<<maxj[k]<<"\n";
}
