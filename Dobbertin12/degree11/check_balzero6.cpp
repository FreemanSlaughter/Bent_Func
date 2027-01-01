// Compile next to check_balvar8.cpp with C++17.
#include <cassert>
#include <iostream>
#define main original_balvar8_main
#include "check_balvar8.cpp"
#undef main

// Enumerate two-forms in six coordinates. Bit positions in a word are
// six-bit monomial masks. The dual uses the complementary mask.
using Word=unsigned long long;
Word bit(int x){return 1ULL<<x;}
int binaryrank(Word P){
 int piv[6]={},k=0;
 for(int i=0;i<6;i++){
  int v=0;
  for(int j=0;j<6;j++)if(i!=j&&(P&bit((1<<i)|(1<<j))))v|=1<<j;
  for(int j=0;j<6;j++)if(v>>j&1){
   if(piv[j])v^=piv[j];else{piv[j]=v;++k;break;}
  }
 }
 return k;
}
const Word Q=bit(3)|bit(12)|bit(48);
int type(Word x){return 5*binaryrank(x)+binaryrank(x^Q)/2;}
int dist[400000];
void build(){
 fill(dist,dist+400000,-1);
 vector<int> pairs;
 for(int a=1;a<64;a++)if(__builtin_popcount(a)==2)pairs.push_back(a);
 for(Word P:{0ULL,bit(3),bit(3)^bit(12),Q,Q^bit(5)}){
  for(int i=0;i<(1<<15);i++){
   Word H=0,D=Q;
   for(int j=0;j<15;j++)if(i>>j&1){
    int a=pairs[j];H^=bit(a);
    for(int b:pairs)if(!(a&b)&&(P&bit(b)))D^=bit(63^a^b);
   }
   int a=type(H),b=type(H^P);
   if(a>b)swap(a,b);
   int &k=dist[10000*type(P)+100*a+b];
   k=k<0?binaryrank(D):min(k,binaryrank(D));
  }
 }
}
int H6(int v){return I(v)*10+K(v);}
int other,zero;
int C6(int a,int b){
 pair<int,int>x=minmax(H6(b),H6(a^b));
 return dist[H6(a)*10000+x.first*100+x.second];
}
// Constant discrepancy on Y
int extra0(){
 int v=jprice[0];int cnt=0,lo=4;
 for(int a=1;a<8;a++)if(I(a)){cnt++;lo=min(lo,I(a));}
 if(cnt==4&&lo==1){
   v=max(v,11*504);

 }
 return v;
}
int jnew(int a){
 if(!a)return extra0();
 int v=jprice[a];
 if(zero&&a==zero){
   int rank=C6(other,4);
   if(rank>=0)v=max(v,(16+(rank?rank/2+1:0))*504);
 }
 int i=a==1?2:1,k=i^a;
 if(r==3&&I(a)==1){
  int ds=0;
  if(!I(i)||!I(k)||dim==1)ds=3;
  else if(I(i)==1&&I(k)==1)ds=2;
  else {
   for(int t=4;t<8;t++)if(!I(t))ds=3;
  }
  if(ds)v=max(v,((n+m(1))*2+4*(n/64)*ds)*63);
 }
 return v;
}
int twist(int i,int k){
 if(r==3){
  if(!i||!k||(max(i,k)==3&&min(i,k)==1))return n/8;
  if(min(i,k)>=2)return 3*n/32;
  return n/16;
 }
 return 0;
}
struct Opt{int a,b,s,t,e,p;};
vector<Opt> ops[4];
bool can(int s,int i){return s==m(i)||s==n-m(i)||(s==n/2&&2*i<8-d);}

bool feasible(int a,int b,int c,int i,int j,int k){
 if(!tri(a,b,c)||a+b+c>2*n)return false;
 int u[]={n-2*a,n-2*b,n-2*c},r[]={i,j,k};
 for(int z=0;z<3;z++){
  int x=(z+1)%3,y=(z+2)%3;
  if(r[z]==r[x]+r[y]&&u[x]&&u[y]&&u[x]*u[y]!=n*u[z])return false;
 }
 return true;
}
void collect(int a){
 int u=a?a:1,v=u==1?2:1,w=u^v;
 int i=I(u),j=a?K(v):I(v),k=a?K(w):I(w);
 ops[a].clear();
 auto &V=ops[a];
 for(int x=0;x<=n;x+=4)if(can(x,i))
 for(int y=0;y<=n;y+=4)if(can(y,j))
 for(int z=0;z<=n;z+=4)if(can(z,k)){
  if(!feasible(x,y,z,i,j,k))continue;
  int s=n-(x+y+z)/2,t=a?n-x-s:s;
  int e=0,p=0;
  if(s==n)e=twist(I(4),K(4));
  if(a&&x==0&&j==3&&k==3&&!I(v)){
   e=max(e,n/64);
   p=max(p,2*(n/64));
  }

  if(extprod(i,j,k))p=max(p,n/16);
  if(zero&&I(other)&&a&&a!=zero){
    p=max(p,2);

    if(H6(other)==12||H6(other)==21)p=max(p,6);
  }
  int l1=0,l2=0;
  for(int f=4;f<8;f++)l1+=1<<I(f),l2+=1<<K(f);
  if(zero&&I(other)&&a==zero&&H6(other)==21&&(H6(4)==30||H6(4)==31)&&H6(4^other)==12&&x==0&&s==48)e=max(e,3);
  if(zero&&I(other)&&!a&&H6(other)==21&&H6(4)==21&&H6(4^other)==21&&s==40)e=max(e,1);
  int unit=2*n;
  int extra=a?7*(18*s-32*(l1+l2)):7*(16*s-32*l1);
  int solo=a?7*(18*s-128*((1<<I(4))+(1<<K(4)))):7*(18*s-128*(1<<I(4))-unit);
  int b=(n-s)*126;
  int r1=b+max(e*252,extra),r2=max(r1,b+solo);
  int base=b+e*252;
  Opt opt={r1,r2,base,t,e,p};
  bool use=true;
  auto less=[](auto x,auto y){return x.a<=y.a&&x.b<=y.b&&x.s<=y.s&&x.t==y.t&&x.p<=y.p;};
  for(auto o:V)if(less(o,opt))use=false;
  if(use){
   V.erase(remove_if(V.begin(),V.end(),[&](auto x){return less(opt,x);}),V.end());
   V.push_back(opt);
  }
 }
}
int hch(int s){
 int w=0;
 for(int a=0;a<=16;a+=2)if(a*a<=s&&s<=(a+4)*(a+4))w=max(w,(128*(s+a*(a+4))+2*a+3)/(2*a+4));
 return max(0,16*s-w);
}
int fnew(){
 for(int a=0;a<4;a++)collect(a);
 int best=1e9;
 for(auto a:ops[0])for(auto b:ops[1])for(auto c:ops[2])for(auto e:ops[3]){
  int t=b.t+c.t+e.t;
  int value=max({a.b+b.b+c.b+e.b,a.b+b.a+c.a+e.a+9*ach(t),a.s+b.a+c.a+e.a+9*hch(t+a.t)});
  int p=max(puv(15),108*(a.p+b.p+c.p+e.p));
  best=min(best,value+p);
 }
 return best;
}

int before=0,after=0;
void screen(int at){
 if(at<8){
  for(auto v:V){
   R[at]=v;bool legal=true;
   for(int a=1;a<at;a++)if(a<(a^at)&&(a^at)<at&&!ok(a,a^at,at))legal=false;
   if(legal)screen(at+1);
  }
  return;
 }
 init();
 if(jbound(15)+max(fbound(15),pglobal(0))+puv(15)>3128*18)return;
 ++before;
 zero=0;
 for(int i=1;i<4;i++)if(!I(i))zero=i;
 other=zero==1?2:1;
 if(zero){
  int u=H6(other);
  if((u==21||u==12||u==30||u==31)&&C6(other,4)<0)return;
 }
 int j=0;
 for(int a=0;a<4;a++)j+=jnew(a);
 if(zero&&!I(other))j=max(j,72*504);
 if(zero&&I(other)==3&&K(other)<=1){
  j+=504;
  if(dim==1)j+=504;
 }
 int f=fnew();
 if(zero&&I(other))f+=216;
 f=max(f,max(fbound(15),pglobal(0))+puv(15));
 if(j+f>3128*18)return;
 ++after;
 cout<<"j,f (scaled) "<<j<<" "<<f<<"   ";
 for(int i=1;i<=7;i++)cout<<I(i)<<K(i)<<" ";
 cout<<"\n";
 assert(zero&&H6(other)==30&&j>=82*504);
 assert(H6(4)==30||j>=85*504);
}
int main(){
 d=2;r=3;n=64;w=8;R[0]={0,3};
 for(int i=0;i<=3;i++)for(int k=0;k<=3;k++)if(tri(i,k,3))V.push_back({i,k});
 build();screen(1);
 assert(before==338&&after==15);
 cout<<before<<" initial, "<<after<<" passed to the final argument.\n";
}
