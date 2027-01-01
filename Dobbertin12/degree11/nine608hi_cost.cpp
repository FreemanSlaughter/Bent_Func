// Degree nine, weight 608. Driver and proof in check_nine608hi.py and nine608hi.md.
#include<bits/stdc++.h>
using namespace std;
int R[1024][169],W[50],mn[5][50],rpow[5]={1,9,81,729,6561};
int nc,nw,inc,nb;
// Core coordinates 0..4 on each slice. Store the restrictions of all
// linear forms and the 28 quadratic coefficients in four 7-bit tables.
struct Cut{
 int wt,b[5],p[8],w[256],t[4][128];
 void input(){
  cin>>wt;for(int&v:b)cin>>v;for(int&v:p)cin>>v;
  for(int i=0;i<256;i++){
   int c=0;
   for(int j=0;j<5;j++) c|=__builtin_parity(i&b[j])<<j;
   w[i]=c;
  }
  int m=0;
  for(int i=0;i<8;i++)for(int j=0;j<i;j++,m++){
   int d=0;
   for(int a=0;a<5;a++)for(int e=0;e<a;e++)
    d|=(((b[a]>>i&b[e]>>j)^(b[a]>>j&b[e]>>i))&1)<<(a*(a-1)/2+e);
   t[m/7][1<<(m%7)]=d;
  }
  for(auto& l:t){l[0]=0;for(int i=1;i<128;i++)if(i&(i-1))l[i]=l[i&(i-1)]^l[i&-i];}
 }
 int val(int g){
  return t[0][g&127]^t[1][g>>7&127]^t[2][g>>14&127]^t[3][g>>21];
 }
};
int rows[1024][5];
char rankmem[32768][1024];
// Input x contains up to three coupling forms and y the core polar.
int rank5(int x,int y){
 int r[8];
 memcpy(r,rows[y],sizeof(rows[0]));
 for(int j=5;j<8;j++){
  r[j]=x&31;x>>=5;
  for(int i=0;i<5;i++)r[i]|=(r[j]>>i&1)<<j;
 }
 int b[8]={},rk=0;
 for(int z:r)while(z){
  int k=__builtin_ctz(z);
  if(b[k])z^=b[k];else{rk++;b[k]=z;break;}
 }
 assert(!(rk&1));return rk/2;
}
int half(int x,int y){
 char& h=rankmem[x][y];
 if(!h)h=1+rank5(x,y);
 return h-1;
}
int bcost[60000][169];
bool ready[60000];
int seen[60000],mass[60000];
// The base-9 digits of h count the eight polar half-ranks.
void makecost(int h){
 ready[h]=true;
 auto f=bcost[h];
 for(int z=0;z<nc;z++)f[z]=999;
 for(int j=0;j<nw;j++){
  int s=0;
  for(int r=0;r<5;r++)s+=h/rpow[r]%9*mn[r][j];
  for(int z=0;z<nc;z++)if(s<=48+2*z)f[z]=min(f[z],W[j]);
 }
 assert(f[0]!=999);
}
// Pack a fourth form into 70 bits.
using T=unsigned __int128;
T sq[28][28];
T div2(unsigned n){
 T r=0;
 for(unsigned a=n;a;a&=a-1)for(unsigned b=a&(a-1);b;b&=b-1)r^=sq[__builtin_ctz(a)][__builtin_ctz(b)];
 return r;
}
void initialize(){
 int j=0,idx[256],pairs[28],h=0;
 for(int m=0;m<256;m++)if(__builtin_popcount(m)==4)idx[m]=j++;
 for(int i=0;i<8;i++)for(int z=0;z<i;z++)pairs[h++]=(1<<i)|(1<<z);
 for(int i=0;i<h;i++) for(int z=0;z<h;z++)if(!(pairs[i]&pairs[z]))sq[i][z]=T(1)<<idx[pairs[i]|pairs[z]];
}
// Only sections with equal divided squares can vanish together.
int cmin(vector<Cut>&cuts,int g,int k,int v1,int v2,int v3){
 int high=0;
 for(auto& c:cuts){
  int r=c.val(g);
  if(k)r|=1<<20 | c.w[v1]<<21;
  else r|=c.w[v1]<<10|c.w[v2]<<15|c.w[v3]<<21;
  T t[8];
  int mx=1;
  for(int i=0;i<8;i++){
   t[i]=div2(r^c.p[i]);
   int n=1;
   for(int j=0;j<i;j++)if(t[i]==t[j])n++;
   mx=max(mx,n);
  }
  high=max(high,16*(8-mx));
  if(high==112)break;
 }
 return high;
}

int main(){
 initialize();
 ios::sync_with_stdio(false);cin.tie(nullptr);
 for(int m=0;m<1024;m++)for(int i=0;i<5;i++)for(int j=0;j<i;j++)
  if(m>>(i*(i-1)/2+j)&1)rows[m][i]|=1<<j,rows[m][j]|=1<<i;
 int n;cin>>n>>inc;vector<Cut> cuts(n);for(auto&c:cuts)c.input();
 cin>>nc>>nw;assert(nw<50&&nc<169);for(int j=0;j<nw;j++)cin>>W[j];
 for(auto&a:mn)for(int j=0;j<nw;j++)cin>>a[j];
 cin>>nb;assert(nb<=1024);for(int t=0;t<nb;t++)for(int j=0;j<nc;j++)cin>>R[t][j];
 int u,g,k,v1,v2,v3,tot=0,first=0,pas=0;

 while(cin>>u>>g>>k>>v1>>v2>>v3){
  ++tot;
  vector<int> V;
  for(auto&c:cuts){
   int z=c.val(g);
   int d=c.w[v1]|c.w[v2]<<5|c.w[v3]<<10,h=0;
   for(int a:c.p)h+=rpow[k+half(d,z^a)];
   if(!ready[h])makecost(h);
   if(!seen[h]++)V.push_back(h);
   mass[h]+=c.wt;
  }
  int lo=-1,hi=-1;
  for(int j=0;j<nc&&R[u][j]>=0;j++){
   int b=R[u][j],s=0;
   for(int h:V){
    int t=bcost[h][j];
    if(t>b){s=INT_MAX;break;}
    s+=mass[h]*t;
   }
   if(s<=inc*b){
    if(lo<0)lo=48+2*j;
    hi=48+2*j;
   }
  }
  for(int h:V)seen[h]=mass[h]=0;
  if(hi<0)continue;
  first++;
  int cm=cmin(cuts,g,k,v1,v2,v3);if(hi<cm)continue;lo=max(lo,cm);
  ++pas;
  cout<<u<<' '<<g<<' '<<k<<' '<<v1<<' '<<v2<<' '<<v3<<' '<<lo<<' '<<hi<<'\n';

 }
 cerr<<tot<<" "<<first<<" "<<pas<<"\n";
}
