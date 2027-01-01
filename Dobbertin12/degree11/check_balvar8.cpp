// Balanced rank eight. Compile with g++ -O3 -std=c++17.
// Comparison in units of 1/504. See balvar8.md for definitions and output.
#include <algorithm>
#include <array>
#include <vector>
#include <cstdio>
#include <map>

#include <tuple>
using namespace std;
int d,r,n,w,dim; struct pairr{int i,k;}; pairr R[8];vector<pairr> V;
int m(int i){return n/2-(n>>(1+i));}
int I(int a){return R[a].i;} int K(int a){return R[a].k;}
bool tri(int a,int b,int c){return a+b>=c && a+c>=b && b+c>=a;}
bool ok(int a,int b,int c){return tri(I(a),I(b),I(c))&&tri(I(a),K(b),K(c))&&tri(K(a),I(b),K(c))&&tri(K(a),K(b),I(c));}
// H(s) in units of 1/56, rounded down.
int ach(int s){
 if(s<=64)return 0;
 int root=0;
 for(int b=4096;b;b>>=1)if((root+b)*(root+b)<=16384*s)root+=b;
 return max(0,16*s-root-(root*root<16384*s));
}
int jprice[8], ss[4],tt[4],extra[4],solo[4],fixerr[4];
void init(){
 int tot=0,nz=0,im=0;
 for(int a=1;a<8;a++){
   if(I(a))nz++;
   tot+=m(I(a));im=max(im,I(a));
 }
 dim=nz==0?0:nz==4?1:nz==6?2:3;
 int l=max(8*w,tot);
 if(dim==1 && im==1)l=max(l,n+8*(r==3?n/32:0));
 if(d==1 && dim==1 && I(1)==3 && K(1)==0)l=max(l,8*30);
 jprice[0]=l*63;
 for(int a=1;a<8;a++){
  int v=m(I(a));
  if(I(a)==0){
   bool dep=dim<2;
   bool eq=false,small=false;
   for(int b=1;b<8;b++){eq|=K(b)==0;small|=I(b)==1;}
   if(dep)v=max(v,2*w);
   if(r==3 && (eq||small))v=max(v,n/8);
  }
  jprice[a]=(n+v)*126;
 }
 int lambda=0,b0=0;
 for(int a=4;a<8;a++)lambda+=(1<<I(a))+(1<<K(a)),b0+=1<<I(a);
 ss[0]=n-(m(I(1))+m(I(2))+m(I(3)))/2;tt[0]=ss[0];
 int s=ss[0];
 extra[0]=max({0,7*(16*s-32*b0),7*(18*s-128*(1<<I(4))-2*n),9*ach(s)});
 for(int a=1;a<=3;a++){
    int b=a==1?2:1,c=a^b;
    int s=ss[a]=n-(m(I(a))+m(K(b))+m(K(c)))/2;
    extra[a]=max(0,7*(18*s-32*lambda)); // disjoint active support
    solo[a]=max(extra[a],7*(18*s-128*((1<<I(4))+(1<<K(4)))));
    // At S=n the label is affine. Allow either a missing half or constant errors.
    int l=0;
    if(s==n){
      if(d==1)l=8;
      if(d==2&&r==3)l=4;
    }
    fixerr[a]=l*252;
    int se=l?0:min(s,32*lambda/18);
    tt[a]=max(0,se-(n>>(1+K(b)))-(n>>(1+K(c))));
 }
}
int jbound(int cls){
 int j=0;
 for(int a=0;a<8;a++) if(cls>>a&1)j+=jprice[a];
 if(d==1 && (cls&1) && dim==0) j=max(j,63*504);
 if(d==2 && (cls&1) && dim==0)j=max(j,64*504);
 if(d==3 && dim==0)j=max(j,64*504);
 if((cls&15)==0)j=max(j,72*504);
 return j;
}
int fbound(int cls){
 int s1=0,ba=0,bb=0;
 int t=0,n1=0,bx=0;
 for(int a=0;a<4;a++)if(cls>>a&1){
  s1+=(n-ss[a])*126;
  t+=tt[a];
  if(a){
    ba+=max(fixerr[a],extra[a]);
    bb+=max(fixerr[a],solo[a]);
  }
 }
 for(int a=4;a<8;a++)if(cls>>a&1){
   n1+=n;bx+=1<<I(a);
 }
 if(cls&1)bb+=extra[0];
 int P=max(bb,ba+9*ach(t));
 if(n1){
  int c=0;
  if(d==1 && (!I(1)||!I(2)||!I(3))) c=8;
  P+=max(c*252, c*108+7*(7*n1-128*bx));
 }
 return s1+P+n1*63;
}
struct group{int jt,ft,jo,fo,jc,fc;
 map<tuple<int,int,int,int>,array<int,14>> out;
 int cnt[4]={},low[4]={1<<22,1<<22,1<<22,1<<22};};
vector<group> gs;
int globalF[2][5000];
int code(int a){return 4*I(a)+K(a);}

int pglobal(int e){
 int x[3]={1,2,3};int ind=0;
 for(int a:x)ind=16*ind+code(a);
 int &res=globalF[e][ind];if(res)return res;
 res=10000000;
 struct D{int i,j,p,q;};
 vector<D> U[3];
 for(int a:x){
  if(d==1&&a==1){
   if(!e){int p=m(I(a))*2;U[a-1].push_back({0,0,p,p});}
   else {int p=m(K(a))*2;U[a-1].push_back({0,0,p,256-p});}
  }else for(int i=1+I(a);i<=min(4,d+I(a));i++)for(int j=1+K(a);j<=min(4,d+K(a));j++){
    if(i+j<5)continue;
    int p=128-(128>>i)-(128>>j),q=128-(128>>i)+(128>>j);
    U[a-1].push_back({i,j,p,q});
  }
 }
 for(auto A:U[0])for(auto B:U[1])for(auto C:U[2]){
  if(d==2&&(!tri(A.i,B.i,C.i)||!tri(A.j,B.j,C.i)||!tri(A.i,B.j,C.j)||!tri(A.j,B.i,C.j)))continue;
  int p=(A.p+B.p+C.p)/2,q=(A.q+B.q+C.q)/2;
  int s=max(0,256-q);
  res=min(res,p*126+9*ach(s));
 }
 return res;
}

bool qnonzero(int a){
 if(I(a)==0||K(a)==0)return false;
 if(r==3)return true;
 if(r==2)return max(I(a),K(a))>=3||I(a)+K(a)==2;
 return I(a)>2||K(a)>2;
}
bool extprod(int a,int b,int c){
 int lo=min({a,b,c}),hi=max({a,b,c});
 return lo>0&&(hi>=3||a+b+c==2*hi);
}
int puv(int mask){
 int must=0;
 for(int a=0;a<4;a++)if(mask>>a&1){
  int u= a&2?K(1):I(1),v=a&1?K(2):I(2),w=u+v;w=(a==1||a==2)?K(3):I(3);
  if(extprod(u,v,w))must|=1<<a;
 }
 int mn=5;
 for(int z=0;z<16;z++)if((z&must)==must&&(z&mask)==z){
   bool ok=true;
   for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)if(((mask^z)>>a&1)&&((mask^z)>>b&1)&&qnonzero(a^b))ok=false;
   if(ok)mn=min(mn,__builtin_popcount(z));
 }
 return mn*(n/16)*108;
}
bool ctr(int a){return r==3 && I(a)%2 && I(a)+K(a)==r;}
int jfurther(int cls){
 int j=0;
 if(d==1&&dim<=2)for(int a=1;a<8;a++)if((cls>>a&1)&&ctr(a))j+=504;
 if((cls&15)==0){
  if(d==1){
    // D pair discrepancy retains top C3+U V
    if(!I(1)||!I(2)||!I(3)){
       int floor=0;for(int a=4;a<8;a++)if(cls>>a&1)floor+=max(8,m(I(a))/4+(ctr(a)?1:0));
       j=max(j,504*(64+floor)-jbound(cls));
    }
  }
 }
 return j;
}

void rec(int a){
 if(a<8){
   for(auto v:V){
    R[a]=v;bool good=true;
    for(int b=1;b<a;b++)if(b<(b^a)&&(b^a)<a&&!ok(b,b^a,a)){good=false;break;}
    if(good)rec(a+1);
   }
   return;
 }
 init();int jf[256]={},ff[256]={};
 for(auto &g:gs){
   int &j=jf[g.jc]; if(!j)j=jbound(g.jc);
   int &f=ff[g.fc]; if(!f)f=fbound(g.fc);
   if(j+f>3128*18)continue;
   if(g.ft==0)f=max(f,pglobal(g.fo!=0));
   if(j+f>3128*18)continue;
   int more=jfurther(g.jc)+puv(g.fc&15);
   if(j+f+more>3128*18)continue;
   if(g.jt==1 || (d==1 && g.jt==2 && g.fo==0 && g.jo==0)) {
  printf("row%d%d %d %d %d %d %d ",d,r,g.jt,g.fo,j,f,more);
  for(int a=1;a<=7;a++){printf(" %02d",10*I(a)+K(a));}
  puts("");
 }
 g.cnt[dim]++;
   g.low[dim]=min(g.low[dim],j+f+more);
   int cw=0;for(int i=1;i<4;i++)cw+=I(i)!=0;
   auto &v=g.out[{dim,cw,I(4),K(4)}];
   if(!v[0]||v[0]>j+f+more){v[0]=j+f+more;v[1]=j; v[2]=f;for(int i=1;i<=7;i++)v[i+2]=10*I(i)+K(i);}
 }
}
void go(){
 for(auto &row:globalF){for(auto &v:row)v=0;}
 V.clear();R[0]={0,r};n=256>>d;w=r<2?0:r==2?n/16:n/8;
 for(int i=0;i<=(8-d)/2;i++)for(int j=0;j<=(8-d)/2;j++)if(tri(i,j,r))V.push_back({i,j});
 gs.clear();
 for(int jt=0;jt<3;jt++)for(int ft=0;ft<3;ft++){
   if(ft==1||(ft==2)!=(jt==2))continue;
   if(d==3&&jt!=2)continue;
   int base=jt==2?1<<(d-1):1<<d;
   for(int jo=0;jo<4;jo+=base)for(int fo=0;fo<4;fo+=base){
    if(jo&&jt==1)continue;
    // GL2 action on u,v when d=1 varying alpha, set J offset to 1 or0 and F to 1 or 2
    if(jt==2&&d==1&&(jo>1||fo>2||(!jo&&fo==2)))continue;
    int jc=0,fc=0;
    for(int c=0;c<base;c++){
      jc|=1<<(c+jo+(jt==1?4:0));fc|=1<<(c+fo);
      if(jt==2)jc|=1<<(c+4+jo),fc|=1<<(c+4+fo);
    }
    gs.push_back({jt,ft,jo,fo,jc,fc,{}});
   }
 }
 rec(1);
 for(auto &g:gs){
  printf("%d %d %d %d %d %d %zu :",d,r,g.jt,g.ft,g.jo,g.fo,g.out.size());
  for(int i=0;i<4;i++){ if(g.cnt[i]) printf(" %d@%.2f",g.cnt[i],g.low[i]/504.);else printf(" -"); }
  puts("");
  for(auto &[key,v]:g.out){
    auto [D,cw,i,j]=key;
    printf("    %d %d %d%d %.2f %.2f %.2f",D,cw,i,j,v[0]/504.,v[1]/504.,v[2]/504.);
    for(int a=1;a<=7;a++){printf(" %02d",v[a+2]);}
    puts("");
  }
 }
 fflush(stdout);
}
int main(){
 for(d=1;d<=3;d++)for(r=4-d;r<=(8-d)/2;r++)go();
 return 0;
}
