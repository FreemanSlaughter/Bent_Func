#include<bits/stdc++.h>
using namespace std;
int T,S;
struct R{
 int i,k,u,n;
 int tr()const{return i+k==4?i%2:min(i,k)==1?0:-1;}
 int m()const{return 128-(128>>i);}
 int bias(bool a=false)const{return a?n-u+128-T:128-u-n;}
 string str()const{return to_string(i)+to_string(k)+"."+to_string(u)+"."+to_string(n);}
};
bool tri(int a,int b,int c,int t=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*t;}
// Scalar restrictions to a six-flat cut out by a component of weight 64.
bool cut(R a,R b,R d){
 for(int t=0;t<2;t++){
  if(t){swap(a.i,a.k);a.n=T-a.n;swap(d.i,d.k);d.n=T-d.n;}
  if(a.i!=1||a.u+a.n!=64)continue;
  int u=(a.u+b.u-d.u)/2, n=(a.n+b.n-d.n)/2;
  int r=a.k==3?3:2;
  bool valid=false;
  for(int i=0;i<=3;i++)for(int k=0;k<=3;k++){
   if(!tri(i,k,r))continue;
   if(i>min(b.i,d.i)||i+2<max(b.i,d.i))continue;
   if(k>min(b.k,d.k)||k+2<max(b.k,d.k))continue;
   int h=32-u-n,l=32-u-a.n+n;
   if((h||i==3)&&abs(h)!=(32>>i))continue;
   if((l||k==3)&&abs(l)!=(32>>k))continue;
   if(i+k==r&&h&&l&&h*l!=32*(32-a.n))continue;
   valid=true;
  }
  if(!valid)return false;
 }
 return true;
}
bool ok(R a,R b,R c){
 if(!cut(a,b,c)||!cut(b,c,a)||!cut(c,a,b))return false;
 if(!tri(a.i,b.i,c.i)||!tri(a.u,b.u,c.u,S)||!tri(a.n,b.n,c.n,T)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;
 if(min({a.tr(),b.tr(),c.tr()})>=0&&((a.tr()+b.tr()+c.tr())%2))return 0;
 for(int i:{0,3,5,6}){
   int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
   int b0[]={a.bias(i&1),b.bias(i&2),c.bias(i&4)};
   for(int j=0;j<3;j++){
     int x=(j+1)%3,y=(j+2)%3;
     if(v[x]+v[y]==v[j]&&b0[x]&&b0[y]&&b0[x]*b0[y]!=128*b0[j])return false;
   }
 }
 for(int i:{1,2,4,7})
 if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==4&&a.bias(i&1)*b.bias(i&2)*c.bias(i&4)*(128-T)<0)return 0;
 return 1;
}
vector<R> A;
bool C[100][100][100];
int x[8],N;
int c(R a){return 10*a.i+a.k;}
bool line(int pat){
 static set<int> patterns={222222,222232,223131,223132,223232,223333,224242,224243,224343,313132,313232,313342,313343,323232,323333,323342,323343,324242,324243,324343,343434,344343};
 return patterns.count(pat);
}
int type(int a,int b){
 int v[]={c(A[x[a]]),c(A[x[b]]),c(A[x[a^b]])};
 sort(v,v+3);return 10000*v[0]+100*v[1]+v[2];
}
int bound(int pat){
 int a=pat/10000,b=pat/100%100,d=pat%100;
 if(a==4)return 87;
 if(b==40||d==40){
  int v=a;
  return v==13||v==31?80:v==14||v==41?87:v==22?79:v==23||v==32?82:v==24||v==42?83:v==33?84:v==34||v==43?85:86;
 }
 if(a==14&&b%10==1&&d%10==1)return 87;
 if(a<20)return 80;
 if(!line(pat))return 79;
 return pat==223131||pat==224242?72:76;
}
int plane(int a,int b,int u[4],int v[4]){
 int w[]={0,x[a],x[b],x[a^b]};
 int su=0,sv=0;
 for(int z=1;z<=3;z++){su+=A[w[z]].u;sv+=A[w[z]].n;}
 u[0]=120-su/2;v[0]=136-sv/2;
 for(int z=1;z<=3;z++){u[z]=su/2-A[w[z]].u;v[z]=sv/2-A[w[z]].n;}
 bool zero=false;
 for(int z=0;z<4;z++){
  if(u[z]==2||v[z]==2)return -1;
  if(!u[z]||!v[z])zero=true;
 }
 return zero?0:1;
}
int jfloor(int h){
 if(h==2){
  int u[4],v[4],flag=plane(1,2,u,v);
  if(flag<0)return 1000;
  return max(bound(type(1,2)),flag?0:79);
 }
 int exterior=0;
 for(int i=1;i<8;i++)if(!A[x[i]].i)exterior=i;
 int J=88;
 for(int a=1;a<8;a++)for(int b=a+1;b<8;b++)if((a^b)>b){
  int u[4],v[4],flag=plane(a,b,u,v);
  if(flag<0)return 1000;
  if(exterior&&a!=exterior&&b!=exterior&&(a^b)!=exterior)
   return max(bound(type(a,b)),flag?0:79);
 }
 if(exterior)return 1000;
 for(int i=1;i<8;i++)if(A[x[i]].i==1){
  int j=80;
  for(int a=1;a<8;a++)for(int b=a+1;b<8;b++)if((a^b)>b&&a!=i&&b!=i&&(a^b)!=i){
   int u[4],v[4];
   if(!line(type(a,b))||plane(a,b,u,v)==0)j=86;
   if(A[x[a]].k==1&&A[x[a^i]].k==1)j=max(j,84);
  }
  J=min(J,j);
 }
 return J;
}
int addD;
int w[4],idx[4],g[4],z[4],best;
void search(int at,int sum){
 if(at==4){
  if(sum<136)return;
  int p=(sum-136)/2,d=0;
  if(p>=best)return;
  for(int i=0;i<4;i++){
   int t=g[i]+p-(i?A[w[i]].n:136-A[w[i]].n);
   if(t%2||t<0||t>2*min(g[i],p))return;
   d+=A[w[i]].u-(i?A[idx[i]].u:0);
  }
  if(d%4)return;
  for(int i=0;i<4;i++){
   int k=d/4;
   if(i)for(int l=1;l<4;l++)if(i!=l)k-=(A[w[l]].u-A[idx[l]].u)/2;
   if(k<0||k>z[i])return;
  }
  best=min(best,p+addD*(d/4));
  return;
 }
 for(int j=0;j<N;j++){
  int b=at?A[j].n:136-A[j].n;
  if(abs(g[at]-b)>=best||sum+b>=136+2*best)continue;
  bool good=true;
  for(int i=0;i<at;i++)if(!C[j][w[i]][idx[i^at]])good=false;
  if(!good)continue;
  w[at]=j;search(at+1,sum+b);
 }
}
int memo[2][100][100][100];
int pmin(int a,int b,int cap){
 int u[]={x[a],x[b],x[a^b]}; sort(u,u+3);
 int& y=memo[addD][u[0]][u[1]][u[2]];
 if(y>=cap)return cap;
 for(int i=0;i<3;i++)idx[i+1]=u[i];
 int su=0,sv=0;
 for(int t:u){su+=A[t].u;sv+=A[t].n;}
 z[0]=120-su/2;g[0]=136-sv/2;
 for(int i=1;i<4;i++){z[i]=su/2-A[idx[i]].u;g[i]=sv/2-A[idx[i]].n;}
 best=cap;search(0,0);
 if(best<cap)y=best;
 else y=max(y,cap);
 return best;
}
int B=3264000,count2,count3;
// Frequency cost in units 1/28000. The support has even weight and xor zero.
int freq2(int m){
 int w=0;
 for(int r=0;r<=12;r+=2)if(r*r<=m&&(r+4)*(r+4)>=m)
  w=max(w,(1000*(m+r*(r+4))+2*r+3)/(2*r+4));
 return max(0,18000*m-128*w);
}
int zero(int s){return (s<=8?18000:14000)*s;}
void test2(){
 int u[4],v[4];
 if(plane(1,2,u,v)<0)return;
 int j=jfloor(2);
 int score=28000*j+14000*(120-u[0])+zero(v[0]);
 for(int i=1;i<4;i++)score+=freq2(v[i]);
 int p=type(1,2);
 if(p==133140||p==144041){
  int extra=0;
  for(int t=1;t<=3;t++){
   R a=A[x[t]];
   if(a.i==1)extra=a.u+a.n==64?(a.k==3?3:4):(a.k==3);
   if(!a.k&&a.n!=136){extra=0;break;}
  }
  score+=28000*extra;
 }
 if(score>B)return;
 int lo=pmin(1,2,(B-score)/12000+1);
 addD=0;
 if(score+12000*lo>B)return;
 ++count2;
 cout<<"2 "<<j<<" "<<lo;
 for(int i=1;i<=3;i++)cout<<" "<<A[x[i]].str();
 cout<<"\n";
}

int freq3(int m){
 long long t=16384000000LL*m;
 int lo=0,hi=2000000;
 while(lo+1<hi){
  int a=(lo+hi)/2;
  if(1LL*a*a<=t)lo=a;
  else hi=a;
 }
 return max(0,18000*m-hi);
}
int cost(R a){return a.u;}
bool canon();
void test(int su,int sv,int nr){
 int j,G[8],H[8];
 if(nr>1)return;

 if(sv>544||su>356||su%4||sv%4)return;
 if(7*(su-sv+8*(nr?72:80))>2*(3264-68*28))return;
 j=jfloor(3);
 if(7*(su-sv+8*j)>2*(3264-68*28))return;

 for(int b=1;b<=7;b++){
  int gu=0,gv=0;for(int i=1;i<=7;i++){
   if(__builtin_parity(i&b))gu+=A[x[i]].u,gv+=A[x[i]].n;
  }
  G[b]=(gu*2-su)/4;H[b]=(gv*2-sv)/4;
  if(G[b]<0||H[b]<0)return;
 }
 if(sv>544||su>480)return;
 int score=28000*j+3500*su+zero(136-sv/4);
 for(int i=1;i<=7;i++)if(H[i]>50)score+=freq3(H[i]);
 if(score>B)return;
 if(!canon())return;
 int cap=(B-score)/12000+1;
 int tot=0;
 for(int a=1;a<8;a++)for(int b=a+1;b<8;b++)if((a^b)>b){
  int u[4],v[4];
  if(plane(a,b,u,v)<0)return;
  int p=pmin(a,b,cap);
  if(p>=cap)return;
  if(B-score<384000){
   addD=1;p=pmin(a,b,(B-score)/3000+1);addD=0;
  }
  tot+=p;
 }
 if(B-score<384000&&3000*tot>B-score)return;
 ++count3;
 cout<<"3 "<<j<<" "<<tot;
 for(int i=1;i<=7;i++)cout<<" "<<A[x[i]].str();
 cout<<"\n";
}
bool canon(){
 for(int a=1;a<=7;a++)if(x[a]==x[1])for(int b=1;b<=7;b++)if(a!=b&&x[b]==x[2]){
 if(x[a^b]<x[3])return false;
 if(x[a^b]==x[3])for(int d=1;d<=7;d++)if(d!=a&&d!=b&&d!=(a^b)){
 if(tie(x[d],x[d^a],x[d^b],x[d^a^b])<tie(x[4],x[5],x[6],x[7]))return false;
 }
 }
 return true;
}
void rec(int at,int su,int sv,int nr){
 if(at==8){test(su,sv,nr);return;}
 int start=at==2&&nr==1?0:x[at==2?1:at<=4?2:4];
 for(int z=start;z<N;z++){
  auto a=A[z];int least=cost(A[at==1||at==2||at==4?z:start]);
  if(7*(su+cost(a)+(7-at)*least)>2*(3264-(nr?72:80)*28))break;
  if(sv+a.n>544)continue;
  if(!a.i)continue;
  bool can=true;

  x[at]=z;
  for(int i=1;i<at;i++)if((i^at)<i){
   if(!C[z][x[i]][x[i^at]]){can=false;break;}

  }
  if(!can)continue;
  rec(at+1,su+a.u,sv+a.n,nr);
 }
}
int main(){
 T=136;S=120;
 for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
 if(i+k==4&&a*b>0)continue;
 if((i==4&&!a)||(k==4&&!b))continue;
 int w=128+a*(128>>i),u=(w-8+b*(128>>k))/2,v=w-u;
 if(u>=0&&v>=0&&u<=120&&v<=136)A.push_back({i,k,u,v});
 }
 sort(A.begin(),A.end(),[](R a,R b){return make_tuple(cost(a),a.i,a.k,a.u)<make_tuple(cost(b),b.i,b.k,b.u);});
 N=A.size();assert(N==96);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(A[i],A[j],A[k]);
 for(int i=0;i<N;i++)for(int j=i;j<N;j++)for(int k=j;k<N;k++){
  if(!C[i][j][k]||!(A[i].u+A[i].n)||!(A[j].u+A[j].n)||!(A[k].u+A[k].n))continue;
  x[1]=i;x[2]=j;x[3]=k;
  test2();
 }
 for(int z=0;z<N;z++){
  R a=A[z]; if(a.u+a.n==0||a.u>=119)continue;
  x[1]=z;rec(2,a.u,a.n,!a.i);

 }
 cout<<"Numerical rows for h=2,3: "<<count2<<" "<<count3<<"\n";
}
