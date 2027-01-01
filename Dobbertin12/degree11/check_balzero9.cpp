#include<bits/stdc++.h>
using namespace std;
struct Gl{int i,k,p,n;
int a()const{return 256-p-n;}
int b()const{return n-p;}
int m()const{return 256-(256>>i);}
string str()const{return to_string(i)+to_string(k)+"."+to_string(p)+"."+to_string(n);}
};
vector<Gl> rows;
bool tri2(int a,int b,int c,int m=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*m;}
bool okG(Gl a,Gl b,Gl c){
 if(!tri2(a.p,b.p,c.p,256)||!tri2(a.n,b.n,c.n,256)||!tri2(a.i,b.i,c.i)||!tri2(a.i,b.k,c.k)||!tri2(a.k,b.i,c.k)||!tri2(a.k,b.k,c.i))return false;
 for(int i:{0,3,5,6}){
  int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
  int u[]={i&1?a.b():a.a(),i&2?b.b():b.a(),i&4?c.b():c.a()};
  for(int j=0;j<3;j++){
   int x=(j+1)%3,y=(j+2)%3;
   if(v[x]+v[y]==v[j]&&u[x]&&u[y]&&u[x]*u[y]!=256*u[j])return false;
  }
 }
 return true;
}
int N;bool C[160][160][160];

void setup(){
 for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
  if(i+k==4&&a&&b)continue;
  int p=128-a*(128>>i)-b*(128>>k),n=128-a*(128>>i)+b*(128>>k);
  if(p>=0&&n>=0&&p<=256&&n<=256)rows.push_back({i,k,p,n});
 }
 N=rows.size();assert(N==115);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){
  C[i][j][k]=okG(rows[i],rows[j],rows[k]);
 }
}
int mi[4],ww[4],s[4],h[4],best,calls;
int j2;
void recG(int t,int sum){
 if(t==4){
  int p=(sum-256)/2;
  if(p<0||p>=best)return;
  int d=0,M=0;
  for(int i=0;i<4;i++){
   auto r=rows[ww[i]];
   int a=s[i]+p-(i?r.n:256-r.n);
   if(a%2||a<0||a>2*min(s[i],p))return;
   d+=r.p-(i?rows[mi[i]].p:0);
   M+=r.m();
  }
  d/=4;
  if(d<0||p+d+max(0,M/4-j2)>=best)return;
  for(int i=0;i<4;i++){
   int a=d;
   if(i)for(int j=1;j<=3;j++)if(j!=i)a-=(rows[ww[j]].p-rows[mi[j]].p)/2;
   if(a<0||a>h[i])return;
  }
  int cost=p+d+max(0,M/4-j2);
  cout<<j2<<" "<<cost<<" "<<p<<" "<<d<<" ";
  for(int i=1;i<4;i++)cout<<rows[mi[i]].str()<<" ";
  for(int i:ww)cout<<rows[i].str()<<" ";
  cout<<endl;

  calls++;assert(j2==156&&p==20&&!d);
  assert(rows[ww[3]].str()=="04.0.0");
  return;
 }
 for(int i=0;i<N;i++){
  int v=t?rows[i].n:256-rows[i].n;
  if(sum+v>=256+2*best||abs(v-s[t])>=best)continue;
  bool can=true;
  for(int a=0;a<t;a++)if(!C[i][ww[a]][mi[a^t]])can=false;
  if(can)ww[t]=i,recG(t+1,sum+v);
 }
}
int main(){
 setup();
 vector<int> v;
 for(int i=0;i<N;i++)if(rows[i].i>=2&&rows[i].k>=1&&rows[i].i+rows[i].k>=5)v.push_back(i);
 for(int x:v)for(int y:v)for(int z:v){
  if(x>y||y>z||!C[x][y][z])continue;
  auto a=rows[x],b=rows[y],cc=rows[z];
  int J=(a.m()+b.m()+cc.m())*63;
  int p=(a.p+b.p+cc.p)/2,q=(a.n+b.n+cc.n)/2;
  int m=256-q;
  int mmax=0;
  for(int r=0;r<=16;r+=2)if(r*r<=m&&(r+4)*(r+4)>=m)mmax=max(mmax,(128*(m+r*(r+4))+2*r+3)/(2*r+4));
  int F=p*126+9*max(0,16*m-mmax);
  if(J+F>3128*18)continue;
  j2=(J+251)/252;
  best=(3128*18-J-F)/108+1;
  mi[1]=x;mi[2]=y;mi[3]=z;
  for(int i=0;i<4;i++){s[i]=i?q-rows[mi[i]].n:256-q;h[i]=i?p-rows[mi[i]].p:256-p;}
  recG(0,0);
 }
 assert(calls==1);
}
