// Weight 1024, full variation. See detthree1024.md for the additional tests.
#include<bits/stdc++.h>
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main upstream
#include "check_balvar8.cpp"
#undef main
#pragma GCC diagnostic pop
namespace plane3{
using TS=array<int,8>;
constexpr int N=1024;
int q,C,mon[10],idx[32],h[N],wg[N][N],rad[N][32];
int pc(int x){return __builtin_popcount(x);}
int ls(int x){return __builtin_ctz(x);}
int low(int x){return x&-x;}
int iweight(int x){return 16-(16>>h[x]);}
int type5(int x){return h[x]*3+h[x^q];}
int image(int p,int d){int r=0;while(p){int m=mon[ls(p)];p&=p-1;int a=low(m),b=m^a;if(d&a)r^=b;if(d&b)r^=a;}return r;}
vector<pair<int,int>> orbits(){
 int count=0;for(int i=0;i<32;i++)if(pc(i)==2)mon[count]=i,idx[i]=count++;
 q=1<<idx[3];if(::r==2)q^=1<<idx[12];
 C=::r==2?16:0;
 vector<vector<int>> gen;
 for(int i=1;i<32;i++){
   int x=image(q,i);
   if(!x && pc(i)>1)continue;
   vector<int> v;
   if(x)v.push_back(x);
   else for(int b=1;b<32;b*=2)if(b!=i)v.push_back(b);
   for(int y:v){
    vector<int> a(N);
    for(int p=1;p<N;p++){
      int m=mon[ls(p)],x1=low(m),x2=m^x1;
      int l=x1^((i&x1)?y:0),k=x2^((i&x2)?y:0);
      a[p]=a[p&(p-1)];
      for(int w=l;w;w&=w-1)for(int t=k;t;t&=t-1)if(low(t)!=low(w))a[p]^=1<<idx[low(w)^low(t)];
    }
    assert(a[q]==q);gen.push_back(a);
   }
 }
 for(int p=0;p<N;p++){
  int ct=0;for(int v=0;v<32;v++){rad[p][v]=image(p,v);if(!rad[p][v])ct++;}
  h[p]=(5-ls(ct))/2;
  for(int k=0;k<N;k++){
    wg[p][k]=0;
    for(int a=p;a;a&=a-1)for(int b=k;b;b&=b-1){
     int c=mon[ls(a)],d=mon[ls(b)];
     if(!(c&d))wg[p][k]^=31^c^d;
    }
  }
 }
 vector<int> seen(N*N),stack;
 vector<pair<int,int>> out;
 for(int x=0;x<N*N;x++)if(!seen[x]){
   out.emplace_back(x/N,x%N);seen[x]=1;stack.push_back(x);
   while(!stack.empty()){
    int y=stack.back();stack.pop_back();
    for(auto &a:gen){
      int z=N*a[y/N]+a[y%N];if(!seen[z])seen[z]=1,stack.push_back(z);
    }
   }
 }
 return out;
}
int bound_d(int L,int D){
 if(!D)return 0;
 if(!L)return 2;
 if(h[L]==1&&rad[L][D])return 1;
 return 0;
}
constexpr int cutoff=3128*18;
struct Row{int j,f,score,dim;};
map<int,Row> old,known;
int code(TS z){int v=0;for(int i=1;i<8;i++)v=v*9+type5(z[i]);return v;}
void ranks(int a){
 if(a<8){
  for(pairr p:V){
   R[a]=p;bool good=true;for(int b=1;b<a;b++)if((a^b)<a&&!ok(a,b,a^b))good=false;
   if(good)ranks(a+1);
  }
  return;
 }
 init();
 int j=jbound(255),f=fbound(255);
 if(j+f+puv(15)>cutoff)return;
 int k=0;for(int i=1;i<8;i++)k=k*9+3*I(i)+K(i);
 old[k]={j,f,j+f+puv(15),dim};
}
bool valid(int x,int i){return x==16||(x==16-(16>>i))||(x==16+(16>>i));}
int sub(TS z,int a,int c0,bool high){
 int P=z[1]^((a&2)?q:0),R=z[2]^((a&1)?q:0);
 int i=h[P],j=h[R],k=h[P^R];
 int L=0;for(int b=4;b<8;b++)L+=32*((1<<h[z[b]])+(a?(1<<h[z[b]^q]):0));
 int B=128*((1<<h[z[4]])+(a?(1<<h[z[4]^q]):0));
 int best=99999;
 for(int x=0;x<=32;x+=4)if(valid(x,i))
 for(int y=0;y<=32;y+=4)if(valid(y,j))
 for(int w=0;w<=32;w+=4)if(valid(w,k)&&tri(x,y,w)&&x+y+w<=64){
   int s=32-(x+y+w)/2;
   int e=s==32&& (C^wg[q][z[4]])?2:0;
   int M=max((a?18:16)*s-L,18*s-B-(a?0:64));
   int v=c0;
   if(high&&(!x||!y||!w||x==32||y==32||w==32||(!i&&!j)))v=max(v,4);
   best=min(best,126*(32-s)+max(252*e+126*v,112*v+7*M));
 }
 return best;
}
int proj[4][N];
vector<int> vals[4];
void projections(){
 for(int L=0;L<4;L++){
  vals[L].clear();
  for(int x=0;x<N;x++){
   int y=x;
   if(L){
    int b=low(L);y=0;
    for(int t=x;t;t=t&(t-1)){
     int m=mon[ls(t)];
     if(!(m&b))y^=low(t);
     else if(L==3&&m!=3)y^=1<<idx[m^3];
    }
   }
   proj[L][x]=y;
   if(y==x&&(L||!(x&low(q))))vals[L].push_back(x);
  }
  if(L&&r==1)assert(!proj[L][q]);
 }
}
struct Ext{int p,t,j;};
int joint(TS z,int j,int j0,int pf){
 vector<Ext> v[3];
 for(int a=1;a<=3;a++){
   int i=h[z[a]],k=h[z[a]^q];
   for(int e:{i+1,i+2})for(int f:{k+1,k+2})if(e+f>=4)
   for(int u:{0,64>>e,-(64>>e)})for(int w:{0,64>>f,-(64>>f)})
     v[a-1].push_back({64-u-w,64-u+w,e>i+1?63*(16-iweight(z[a])):0});
 }
 int best=100000;
 for(auto a:v[0])for(auto b:v[1])for(auto c:v[2]){
  if(!tri(a.p,b.p,c.p)||!tri(a.t,b.t,c.t))continue;
  int p=(a.p+b.p+c.p)/2,t=128-(a.t+b.t+c.t)/2;
  if(p>128||t<0)continue;
  int pp=16*504+126*p+9*ach(t);
  best=min(best,max(j,j0+a.j+b.j+c.j)+max(pf,pp));
 }
 return best;
}
// Further uv tests.
int re[32][N];
vector<int> hs[32];
void further_setup(){
 for(int l=0;l<32;l++){
  int x=low(l);hs[l].clear();
  for(int a=1;a<N;a++){
   int m=mon[ls(a)],j=0;
   if(!(m&x))j=low(a);
   else for(int u=l^x;u;u=u&(u-1))if(low(u)!=(m^x))j^=1<<idx[low(u)^(m^x)];
   re[l][a]=re[l][a&(a-1)]^j;
  }
  for(int a=0;a<N;a++)if(re[l][a]==a)hs[l].push_back(a);
 }
}
int further_sub(TS z,int a,int p,int d,int mode,int width=16){
 int P=z[1]^((a&2)?q:0),R=z[2]^((a&1)?q:0);
 int i=h[P],j=h[R],k=h[P^R];
 int L=0;for(int b=4;b<8;b++)L+=32*((1<<h[z[b]])+(a?(1<<h[z[b]^q]):0));
 int B=128*((1<<h[z[4]])+(a?(1<<h[z[4]^q]):0));
 int best=99999;
 for(int x=0;x<=32;x+=4)if(valid(x,i))
 for(int y=0;y<=32;y+=4)if(valid(y,j))
 for(int w=0;w<=32;w+=4)if(valid(w,k)&&tri(x,y,w)&&x+y+w<=64){
   int s=32-(x+y+w)/2;
   int e=s==32&& (C^wg[q][z[4]])?2:0;
   int M=max((a?18:16)*s-L,18*s-B-(a?0:64));
   int v=p;
   if(mode==3&&(!x||!y||!w||x==32||y==32||w==32||(!i&&!j)))v=max(v,4);
   int mismatch=mode>1?s-width:mode==1?s:0;
   int b=max(e,(M-2*v)/36);
   for(int t:{b,b+1})
    best=min(best,126*(32-s)+252*t+max(126*v,108*v+9*(M-36*t))+108*max({0,(d-x-y-w)/4-t,mismatch-v-t}));
 }
 return best;
}
int gamma5[N];
int jmore(TS z,int H){
 int total=0;for(int a:z)total+=iweight(a);
 int P=z[1],R=z[2],S=z[4],sum=0,mh=0;
 for(int i=0;i<4;i++)mh+=iweight(H^z[i]);
 sum+=63*total+108*max(0,mh/2-total/4);
 for(int a=1;a<8;a++){
  int D=C^((a&4)?wg[P][R]:(a&1)?wg[R][S]:wg[P][S]);
  int e=bound_d(z[a],D),m=iweight(z[a]);
  sum+=8*504+126*m+252*e;
  if(a&4){
   int F=gamma5[P]^wg[P][H],G=gamma5[R]^wg[R][H];
   for(int b:{F,G,F^G})sum+=54*max(0,2*(bool(b)+bool(b^D))-m-2*e);
  }else{
   int B=a&2?P:R;
   auto low=[&](int f){return (iweight(f)+iweight(f^z[a])-m)/2;};
   int s=max(mh/2-m/2-16,min(low(H),low(H^B)));
   sum+=108*max(0,s-e);
  }
 }
 return sum;
}
using Word=unsigned;
Word aff[64],qua[N];
using Small=vector<array<unsigned char,3>>;
map<array<int,6>,Small> cache;
void init_aff(){
 for(int a=0;a<64;a++)for(int x=0;x<32;x++)if(pc(a&x)%2^(a>>5))aff[a]|=1u<<x;
 for(int a=1;a<N;a++){
  int m=mon[ls(a)];
  qua[a]=qua[a&(a-1)]^(aff[low(m)]&aff[m^low(m)]);
 }
}
const Small &table(int X,int Y,int H,int a,int k,int mask){
 if(h[Y]>h[X])swap(X,Y),a=(a>>1)|(2*(a&1));
 auto &v=cache[{X,Y,H,a,k,mask}];if(v.size())return v;
 int best[33][33];memset(best,77,sizeof best);
 bool seen[32]={};Word Q=~aff[mask];
 for(int i=0;i<32;i++)if(!(mask&i)&&!seen[i]){
  for(int t=0;t<32;t++)seen[i^rad[X][t]]=true;
  for(int t:{i,i+32}){
   Word U=qua[X]^aff[t];
   for(int j=0;j<64;j++)if(!(mask&j)){
    Word W=qua[Y]^aff[j],C=~(U|W)&Q;
    int s=pc(C);
    Word g=((a&2?~U:U)&(a&1?~W:W))^qua[H];
    for(int m=0;m<64;m++)if(!(m&mask)){
     Word G=(g^aff[m])&Q;
     int p=pc(G),d=pc(G&C);
     best[s][p]=min(best[s][p],k?s-d:d);
    }
   }
  }
 }
 for(int s=0;s<=32;s++){
  int x=100;
  for(int p=0;p<=32;p++)if(best[s][p]<x)v.push_back({(unsigned char)s,(unsigned char)p,(unsigned char)(x=best[s][p])});
 }
 return v;
}
int exact3(TS z,int a,int X,int Y,int H,int l,int k){
 int A=0;for(int b=4;b<8;b++)A+=32*((1<<h[z[b]])+(a?(1<<h[z[b]^q]):0));
 int B=128*((1<<h[z[4]])+(a?(1<<h[z[4]^q]):0));
 int best=1000000;
 auto attempt=[&](int s,int p,int d){
   int M=max((a?18:16)*s-A,18*s-B-(a?0:64));
   int e=s==32&&(C^wg[q][z[4]])?2:0;
   int x=max(e,(M-2*p)/36);
   for(int t:{x,x+1})
     best=min(best,126*(32-s)+252*t+max(126*p,108*p+9*(M-36*t))+108*max(0,d-t));
 };
 if(!l){
  for(auto [s,p,d]:table(X,Y,H,a,k^(a==3),0))attempt(s,p,d);
 }else{
  auto &u=table(X,Y,H,a,a==3,low(l));
  auto &v=table(X,Y,H^re[l][q],a,a!=3,low(l));
  for(auto [s,p,d]:u)for(auto [ss,pp,dd]:v)attempt(s+ss,p+pp,d+dd);
 }
 return best;
}

bool further(TS z,int j,int pf,int paired,int v[],int p[]){
 int cost[4][4][17][17]={};
 for(int l=0;l<32;l++){
  auto r=re[l];int P=r[z[1]],R=r[z[2]],T=r[z[4]],Q=r[q];
  int mode=l?(::r==1&&l<=3?2:3):0;
  bool nz=mode==3||(P&&P!=Q)||(R&&R!=Q);
  int w[4],X[4],Y[4];
  auto cf=[&](int a,int n,int k){
    int &f=cost[a][k][n][w[a]]; if(!f)f=further_sub(z,a,n,0,k,w[a]);return f;
  };
  int base=j+16*504+max(paired,nz?126*16:0);
  for(int a=0;a<4;a++){
   X[a]=P^((a&2)?Q:0);Y[a]=R^((a&1)?Q:0);
   w[a]=16-(iweight(X[a])+iweight(Y[a])+iweight(X[a]^Y[a]))/4;
   base+=cf(a,v[a],mode);
  }
  if(base>cutoff)continue;
  for(int H:hs[l]){
   int floor[4][2],delta[4][2],sum[4][2];
   int pp=0,mm=0,ss=0;
   for(int a=0;a<4;a++){
    int D=T^H^((a&1)?0:P)^((a&2)?0:R);
    for(int f=0;f<2;f++){
     int A=H^(f?Q:0);
     sum[a][f]=iweight(A)+iweight(A^X[a])+iweight(A^Y[a])+iweight(A^X[a]^Y[a]);
     floor[a][f]=max(0,(sum[a][f]-32)/2);
     delta[a][f]=iweight(D^(f?Q:0));
    }
    int n=l?(floor[a][0]+floor[a][1])/2:min(floor[a][0],floor[a][1]);
    int d=l?(delta[a][0]+delta[a][1])/2:min(delta[a][0],delta[a][1]);
    n=max(n,v[a]);
    mm+=n;pp+=max(d,2*p[a]);ss+=cf(a,n,mode);
   }
   if(nz)pp=max(pp,16);
   int last=max(paired,126*pp);
   if(j+last+max(pf+108*mm,ss+16*504)>cutoff)continue;
   if(l){
    int cost=0;for(int a=0;a<4;a++)cost+=exact3(z,a,X[a],Y[a],H,l,0);
    if(j+16*504+last+cost<=cutoff)return true;
    continue;
   }
   int jj=jmore(z,H);if(jj+last+ss+16*504>cutoff)continue;
   for(int lin=0;lin<8;lin++){
    int cm=0,price=0,d[2]={};
    for(int a=0;a<4;a++){
      int b=__builtin_parity(lin&(4|a)),n=max(v[a],floor[a][b]);
      cm+=n;
      for(int i=0;i<2;i++)d[i]+=max(2*p[a],delta[a][i^b^__builtin_parity(a)]);
      price+=further_sub(z,a,n,sum[a][b],b^(a==3));
    }
    int x=max(paired,126*max(nz?16:0,min(d[0],d[1])));
    if(max(j+pf+108*cm,max(j,jj)+16*504+price)+x<=cutoff){
      int cost=0;for(int a=0;a<4;a++){
       int b=__builtin_parity(lin&(4|a));
       cost+=exact3(z,a,X[a],Y[a],H^(b?Q:0),0,b);
      }
      if(max(j,jj)+16*504+x+cost<=cutoff)return true;
    }
   }
  }
 }
 return false;
}

bool viable(TS z,Row g){
 int P=z[1],Y=z[2],S=z[4];
 int tot=0,j=0;
 for(int a=1;a<8;a++){
  int D=C^((a&4)?wg[P][Y]:(a&1)?wg[Y][S]:wg[P][S]);
  tot+=iweight(z[a]);
  j+=8*504+iweight(z[a])*126+bound_d(z[a],D)*252;
 }
 int j0=j+63*tot; j+=max(63*tot,504*(C?2:0));
 j=max(j,g.j);
 if(!tot && ::r==2)j=max(j,71*504);
 int v[4],p[4],c0=0,c1=0,B=0;
 for(int a=0;a<4;a++){
  int D=wg[P^((a&2)?q:0)][Y^((a&1)?q:0)];
  v[a]=D?2:0;p[a]=(C^D^wg[q][S])?2:0;
  c0+=v[a];c1+=p[a];B+=1<<h[z[4+a]];
 }
 int ad=7*(7*128-128*B);
 int pf=g.f-max(ad,0),paired=max(252*c1,108*c1+ad);
 if(j+pf+paired+108*c0>cutoff)return false;
 int f0=16*504,fc=16*504;
 for(int a=0;a<4;a++){
  f0+=sub(z,a,v[a],false);fc+=sub(z,a,v[a],true);
 }
 pf=max(pf,f0-108*c0);
 if(j+pf+paired+108*c0>cutoff)return false;
 pf=joint(z,j,j0,pf)-j;
 if(j+pf+paired+108*c0>cutoff)return false;
 if(!further(z,j,pf,paired,v,p))return false;
 if(j+max(fc,pf+108*c0)+max(paired,126*16)<=cutoff)return true;
 for(int L=0;L<=(r==1?3:0);L++){
  int X=proj[L][P],R=proj[L][Y],T=proj[L][S],Q=proj[L][q];
  bool nonzero=(X&&X!=Q)||(R&&R!=Q);
  for(int H:vals[L]){
   int b=0,c=0;
   for(int a=0;a<4;a++){
    int Z=T^H^((a&1)?0:X)^((a&2)?0:R);
    b+=max(2*p[a],min(iweight(Z),iweight(Z^Q)));
    int U=X^((a&2)?Q:0),W=R^((a&1)?Q:0);
    auto count=[&](int F){return (iweight(F)+iweight(F^U)+iweight(F^W)+iweight(F^U^W)-32)/2;};
    c+=max(v[a],min(count(H),count(H^Q)));
   }
   if(nonzero)b=max(b,16);
   if(j+pf+max(paired,126*b)+108*c<=cutoff)return true;
  }
 }
 return false;
}
vector<int> orbit(int t){
 TS a={};
 for(int i=7;i>=1;i--)a[i]=t%9,t/=9;
 vector<int> v;
 for(int i=1;i<=3;i++)for(int k=1;k<=3;k++)if(i!=k)for(int l=4;l<=7;l++){
  int key=0;for(int s:{i,k,i^k,l,i^l,k^l,i^k^l})key=key*9+a[s];
  v.push_back(key);
 }
 return v;
}
void run(){
 V.clear();R[0]={0,r};w=(r==2?2:0);
 for(int i=0;i<=2;i++)for(int k=0;k<=2;k++)if(tri(i,k,r))V.push_back({i,k});
 old.clear();known.clear();ranks(1);auto pairs=orbits();projections();further_setup();init_aff();
 for(int a=1;a<N;a++)gamma5[a]=gamma5[a&(a-1)]^wg[low(a)][a&(a-1)];
 cerr<<"r="<<r<<" pairs="<<pairs.size()<<endl;
 for(auto [P,Y]:pairs)for(int S=0;S<N;S++){
  TS z={0,P,Y,P^Y,S,P^S,Y^S,P^Y^S};
  int t=code(z);
  if(old.count(t)&&!known.count(t)&&viable(z,old[t]))known[t]=old[t];
 }
 array<int,4> x={},y={},z={},o={};
 for(auto [k,g]:old)x[g.dim]++;
 for(auto [k,g]:known){
  y[g.dim]++;
  auto v=orbit(k);
  bool ok=true;for(int i:v)if(!known.count(i))ok=false;
  if(!ok)continue;
  z[g.dim]++;
  if(*min_element(v.begin(),v.end())!=k)continue;
  o[g.dim]++;
  TS a={};int t=k;for(int i=7;i>=1;i--)a[i]=t%9,t/=9;
  cout<<r<<" "<<g.dim;
  for(int i=1;i<=7;i++)cout<<" "<<a[i]/3<<a[i]%3;
  cout<<endl;
 }
 assert((r==1 && old.size()==3666 && accumulate(z.begin(),z.end(),0)==60 && accumulate(o.begin(),o.end(),0)==17) || (r==2 && old.size()==3383 && accumulate(z.begin(),z.end(),0)==14 && accumulate(o.begin(),o.end(),0)==4));
 for(auto v:{x,y,z,o}){
  int s=0;for(int i:v)cerr<<i<<" ",s+=i;
  cerr<<"total "<<s<<endl;
 }
}
}
int main(){d=3;n=32;for(r=1;r<=2;r++)plane3::run();}
