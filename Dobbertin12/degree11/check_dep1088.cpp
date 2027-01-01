// Dependent polars at weight 1088. Adapted from check_plane1088.cpp.
#include<bits/stdc++.h>
using namespace std;
struct R{int i,k,u,v; int tr()const{return i+k==4?i%2:i*k==4&&min(i,k)==1?0:2;} int m()const{return 128-(128>>i);} int bias(bool t)const{return t?v-u-8:128-u-v;} };
vector<R>S;
bool tri(int a,int b,int c,int n=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*n;}
bool ok(R a,R b,R c){
 if(!tri(a.i,b.i,c.i)||!tri(a.u,b.u,c.u,120)||!tri(a.v,b.v,c.v,136)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;
 if(max({a.tr(),b.tr(),c.tr()})<2&&((a.tr()+b.tr()+c.tr())%2))return 0;
 for(int i:{1,2,4,7})
 if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==4&&a.bias(i&1)*b.bias(i&2)*c.bias(i&4)>0)return 0;
 return 1;
}
bool C[100][100][100]; R B[4],W[4]; int s[4],h[4],num[4],nn[4]; int best,mL,extra,add,cnt;

void rec(int t,int sum){
 if(t==4){
  if(sum%2||sum<136)return;
  int p=(sum-136)/2;
  if(6*p>=best)return;
  int d=0,mm=0,bonus=0;
  for(int i=0;i<4;i++){
   int a=s[i]+p-(i==0?136-W[i].v:W[i].v);if(a%2||a<0||a>2*min(s[i],p))return;
   if(i&&s[i]<=50)bonus+=a/2;
   d+=W[i].u-B[i].u;
   mm+=W[i].m();
  }
  int pay=max(0,(mm-mL)/4-extra);
  // strengthen when possible
  int y=W[3].i,r=W[1].i;
  if(mL==0&&y>0)pay=max(pay,W[3].m()/2);
  if(B[2].i==1&&y==1&&r==1)pay=max(pay,16);
  if(B[2].i==2&&y==1&&r==1)pay=max(pay,8);
  if(d%4||d<0||6*(p+max(0,d/4-add)+pay)+bonus>=best)return;
  for(int i=0;i<4;i++){
   int a=d/4;
   if(i)for(int j=0;j<4;j++)if(j&&i!=j)a-=(W[j].u-B[j].u)/2;
   if(a<0||a>h[i])return;
  }
  // Record every viable plane, without optimizing over the U planes.
  auto show=[](R v){cout<<" "<<v.i<<v.k<<"."<<v.u<<"."<<v.v;};
  for(int i=1;i<4;i++)show(B[i]);
  cout<<"  |";for(auto v:W)show(v);
  cout<<"  p="<<p<<" d="<<d/4<<" Y="<<pay<<" slack<"<<best-6*(p+max(0,d/4-add)+pay)-bonus<<"/14\n";
  ++cnt;
  return;
 }
 for(int z=0;z<(int)S.size();z++){
  auto w=S[z]; int b=t?w.v:136-w.v;
  if(6*abs(s[t]-b)>=best||3*(b+sum-136)>=best)continue;
  bool can=true;for(int j=0;j<t;j++)if(!C[nn[t^j]][z][num[j]]){can=false;break;}
  if(!can)continue;
  W[t]=w;num[t]=z;
  rec(t+1,b+sum);
 }
}
// B[1..3] are the scalar projections. W is a coset of this plane.
int main(){
 for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
 if(i+k==4&&a*b>0)continue;
 if((i==4&&!a)||(k==4&&!b))continue;
 int w=128+a*(128>>i),u=(w-8+b*(128>>k))/2,v=w-u;
 if(u>=0&&v>=0&&u<=120&&v<=136)S.push_back({i,k,u,v});
 }
 int n=S.size();assert(n==96);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)C[i][j][k]=ok(S[i],S[j],S[k]);
 cnt=0;
 for(int i=0;i<n;i++)if(!S[i].i&&S[i].u+S[i].v)for(int j=i;j<n;j++)for(int k=j;k<n;k++){
 if(!C[i][j][k]||S[j].u+S[j].v==0||S[k].u+S[k].v==0)continue;
 B[1]=S[i];B[2]=S[j];B[3]=S[k];nn[1]=i;nn[2]=j;nn[3]=k;
 mL=B[1].m()+B[2].m()+B[3].m();
 int a0=B[2].i,b0=B[2].k;
 int J=array<int,5>{46,56,58,b0==1?60:62,!b0?70:66}[a0];

 int pat=0;
 for(int t=1;t<4;t++)pat=pat*100+10*B[t].i+B[t].k;
 extra=J-mL/4;
 int su=0,sv=0;
 for(auto t:B){su+=t.u;sv+=t.v;}
 assert(su>=40);s[0]=136-sv/2;h[0]=120-su/2;
 int f=14000*s[0]+7000*su;
 bool full=B[1].v<136&&sv/2==136&&su/2==B[1].u;
 for(int pass=0;pass<=(int)full;pass++){
 int f0=f;
 add=0;int bound=100000;
 if(B[1].v<136&&sv/2==B[1].v&&su/2==B[1].u)add=2;
 if(pat==40404&&sv/2==108)add=1;
 if(full){
   assert(B[1].v==64||B[1].v==72);
   if(B[1].v==72){add=pass?6:4;bound=pass?7000:6000;}
   else {add=pass?4:2;if(!pass)bound=7750;}
 }
 f+=28000*add;
 for(int t=1;t<4;t++){
 s[t]=sv/2-B[t].v;h[t]=su/2-B[t].u;
 // Signed indicators have constant transform modulo four.
 int w=0;
 for(int r=0;r<=12;r+=2)if(r*r<=s[t]&&(r+4)*(r+4)>=s[t])
   w=max(w, (1000*(s[t]+r*(r+4))+2*r+3)/(2*r+4));
 if(t==1)w=min(w,bound);
 f+=max(0,18000*s[t]-128*w);
 }
 int margin=3264000-28000*J-f;
 f=f0;
 if(margin<0)continue;
 best=1+margin/2000;
 rec(0,0);
 }
 }
 cout<<"Remaining rows for the section argument "<<cnt<<endl;
 assert(cnt==6);
}
