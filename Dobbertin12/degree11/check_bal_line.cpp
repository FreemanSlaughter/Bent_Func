// Weight 1024, matrix image of dimension one with both uv coefficients zero.
// Compile with g++ -O3 -std=c++17 check_bal_line.cpp
#include<bits/stdc++.h>
using namespace std;
#define main old_line_main
namespace local{
#include "check_balvar8.cpp"
}
#undef main
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main old_nine_main
#include "check_balzero9.cpp"
#pragma GCC diagnostic pop
#undef main

// All prices in 1/504 units. Local classes are indexed by t.
int id(Gl a){return a.i*10+a.k;}
struct Data{int j,f,pa;int ii[8],kk[8];};
map<array<int,5>,vector<Data>> tab;
int M(int i){return 64-(64>>i);}
bool loc(int p,int i){return p==64||abs(64-p)==64>>i;}
int chord(int m){
 int mx=0;
 for(int tr=0;tr<=16;tr+=2)if(tr*tr<=m&&(tr+4)*(tr+4)>=m)mx=max(mx,(128*(m+tr*(tr+4))+2*tr+3)/(2*tr+4));
 return 9*max(0,16*m-mx);
}
int halfmax(int i,int k){
 if(i==0||k==0||(i==3&&k==1)||(k==3&&i==1))return 16;
 if(min(i,k)>=2)return 12;
 return 8;
}
// Prices at the exact two class weights.
int refined(Gl r,Gl p,Gl q,int fo,Data v){
 int a[2]={(p.p+p.n-128)/2,(p.p-p.n+128)/2}, b[2]={(q.p+q.n-128)/2,(q.p-q.n+128)/2};
 int rr[2]={fo?1:0,fo?0:1};
 int H=0,L=0;
 for(int i=4;i<=7;i++)H+=1<<v.ii[i],L+=1<<v.kk[i];
 int best=1000000;
 int k=fo?v.kk[1]:v.ii[1];
 if(fo)swap(b[0],b[1]);
 for(int m:{M(k),64,128-M(k)}){
  int R[2]={m,r.p-m},S[2],A[2],E[2],T[2],B[2]; bool ok=true;
  for(int i=0;i<2;i++){
   int u=i?v.kk[2]:v.ii[2],v1=rr[i]?v.kk[3]:v.ii[3];
   if(!loc(a[i],u)||!loc(b[i],v1)||!loc(R[i],k)||!tri2(a[i],b[i],R[i],128)){ok=false;break;}
   int num[]={R[i],a[i],b[i]},hs[]={k,u,v1};
   for(int j=0;j<3;j++){
    int x=(j+1)%3,y=(j+2)%3;
    if(hs[x]+hs[y]==hs[j]&&num[x]!=64&&num[y]!=64&&(64-num[x])*(64-num[y])!=64*(64-num[j]))ok=false;
   }
   int s=S[i]=128-(R[i]+a[i]+b[i])/2;
   T[i]=128-((fo?128-R[i]:R[i])+(i?128-a[i]:a[i])+(rr[i]?128-b[i]:b[i]))/2;
   E[i]=(s==128?halfmax(v.ii[4],v.kk[4])*252:0);
   A[i]=fo||i?max(E[i],7*(18*s-32*(H+L))):max({E[i],7*(16*s-32*H),9*local::ach(s)});
   int exp=128*((1<<v.ii[4])+((fo||i)?1<<v.kk[4]:0));
   B[i]=max(A[i],7*(18*s-exp-(fo||i?0:256)));
  }
  if(!ok)continue;
  int add=max({B[0]+B[1],(fo?A[0]:E[0])+A[1]+chord(T[0]+T[1]),(fo?B[1]+A[0]+chord(T[0]):0),B[0]+A[1]+chord(T[1])});
  best=min(best,(256-S[0]-S[1])*126+add);
 }
 return best;
}
int refineJ(Gl r,Gl p,Gl q,int jo,Data v){
 int J=63*(p.m()+q.m()+(jo?256:r.m()));
 J=max(J,v.j);
 if(jo)return J;
 int a=v.ii[1],b=v.ii[2],c=v.ii[3];
 // First half has zero matrix, second half has radical v.
 int p0=0;
 for(int i=1;i<8;i++)p0+=M(v.ii[i])*63;
 int dm=0;
 for(int i=1;i<=7;i++)dm=max(dm,v.ii[i]);
 if(!dm)p0=16*504;
 if(dm==1&&p0<=16*504)p0=22*504;
 for(int i=1;i<=7;i++)if(v.ii[i]==3&&v.kk[i]==0)p0=max(p0,30*504);
 int p1=(128+M(a))*126;
 if(a==0&&(b==0||v.ii[4]==0||v.ii[6]==0))p1=max(p1,40*504);
 if(a==1&&(b==0||v.ii[4]==0||v.ii[6]==0||c==0||v.ii[5]==0||v.ii[7]==0))p1+=3*504;
 J=max(J,p0+p1);
 if(r.i>0&&r.i>a){
  // S must have global wt>=m(r.i)/2; sum local weights.
  int lo=999999;
  for(int t:{M(a),64,128-M(a)})for(int u:{M(a),64,128-M(a)}){
   if(t+u<r.m()/2)continue;
   int h=max((128+u)*126,p1);
   lo=min(lo,h+max(p0,t*252));
  }
  J=max(J,lo);
 }
 if(r.i==0&&p.i==1)J=max(J,63*504);
 return J;
}
int strongj(Gl r,Gl p,Gl q,int jo,Data v){
 int j=refineJ(r,p,q,jo,v);
 if(jo)return j;
 int a=v.ii[1],b=v.ii[2],c=v.ii[3];
 int p0=0,p1=32+M(a)/4;
 int nz=0; bool sm=false;
 for(int i=1;i<=7;i++){p0+=M(v.ii[i]);nz+=v.ii[i]!=0;sm|=v.ii[i]==1||!v.kk[i];}
 p0=max(p0/8,16);
 if(nz==4&&p0==16)p0=22;
 if(nz==4&&a==3&&v.kk[1]==0)p0=max(p0,30);
 for(int i=1;i<=7;i++)for(int k=i+1;k<=7;k++){
  int l=v.ii[i],m=v.ii[k],n=v.ii[i^k];
  if(l==1&&m==1)p0=max(p0,n==1?28:0);
 }
 if(!a){
  if(nz<6)p1=40;
  else if(sm)p1=36;
 }
 if(a==1){
  for(int i=2;i<=7;i++){
   if(!v.ii[i])p1=max(p1,v.kk[1]==3?44:43);
   if(v.ii[i]==1&&v.ii[i^1]==1)p1=max(p1,42);
  }
 }
 if(r.i==1&&!a){
   // S affine on both with different slopes.
   int p=max(p0,36);
   if(max({b,v.ii[4],v.ii[6]})>=2)p=max(p,40);
   j=max(j,504*min(p0+48,p+p1));
 }
 if(r.i==2&&a==1){
  int m=max(p0,32);
  j=max(j,504*min(p0+48,m+p1));
 }
 return max(j,504*(p0+p1));
}

// Nine-bit simultaneous comparison, retaining the best price.
void testplane(int t,int sum){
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
  if(cost<best)best=cost;
  return;
 }
 for(int i=0;i<N;i++){
  int v=t?rows[i].n:256-rows[i].n;
  if(sum+v>=256+2*best||abs(v-s[t])>=best)continue;
  bool can=true;
  for(int a=0;a<t;a++)if(!C[i][ww[a]][mi[a^t]])can=false;
  if(can)ww[t]=i,testplane(t+1,sum+v);
 }
}

// Recreate the local list, quotienting by interchange of P and P+R.
void gen(int a){
 using namespace local;
 if(a<8){
  for(auto v:V){
    R[a]=v;bool good=true;
    for(int b=1;b<a;b++)if(b<(b^a)&&(b^a)<a&&!ok(b,b^a,a)){good=false;break;}
    if(good)gen(a+1);
  }
  return;
 }
 if(10*I(2)+K(2)>10*I(3)+K(3))return;
 init();
 for(int jo:{0,2})for(int fo:{0,2}){
   int jm=3<<jo,fm=3<<fo;
   int j=jbound(jm)+jfurther(jm);
   int f=max(fbound(fm),pglobal(fo!=0)),pa=puv(fm);
   if(j+f+pa>3128*18)continue;
   Data v={j,f,pa};
   for(int t=1;t<=7;t++)v.ii[t]=I(t),v.kk[t]=K(t);
   array<int,5> x{jo,fo,10*I(1)+K(1),10*I(2)+K(2),10*I(3)+K(3)};
   tab[x].push_back(v);
 }
}
int main(){
 setup();
 local::d=1;local::r=3;local::R[0]={0,3};local::n=128;local::w=16;
 for(int i=0;i<=3;i++)for(int k=3-i;k<=3;k++)local::V.push_back({i,k});
 gen(1);
 int ct[4]={},indep=0;
 for(auto &[a,vs]:tab){
 auto [jo,fo,g,x,y]=a;
 for(int n=0;n<N;n++){
   auto r=rows[n];
   if(r.i<g/10||r.i>g/10+1||r.k<g%10||r.k>g%10+1)continue;
   if(fo&&r.p+r.n!=256)continue;
   if(!fo&&r.p!=r.n)continue;
   for(int l=0;l<N;l++)for(int t=0;t<N;t++){
    auto p=rows[l],q=rows[t];
    if(id(p)!=x+11||id(q)!=y+11||!C[n][l][t]||(x==y&&l>t))continue;
    // each of P,P+R restricted both classes, weights p0,p1 etc.
    int h=(p.p+r.p+q.p)/2,m=256-(p.n+r.n+q.n)/2;
    int F=h*126+chord(m);
    // These derivatives require at least 16 or 12 active points, respectively.
    int act=(!fo&&!r.i&&r.p==128)?16:0;
    if(!fo&&g==12&&x==21&&y==30)act=max(act,12);
    bool live=false;
    int minj=999999,minsum=999999;
    for(auto &v:vs){
      int j=strongj(r,p,q,jo,v),f=max({F,v.f,refined(r,p,q,fo,v)});
      if(j+f+max(v.pa,act*108)<=3128*18){
        live=true,minj=min(minj,j),minsum=min(minsum,j+f);
      }
    }
    if(!live)continue;
    int j=minj;j2=j/252;
    mi[1]=n;mi[2]=l;mi[3]=t;
    for(int i=0;i<4;i++){s[i]=i?256-m-rows[mi[i]].n:m;::h[i]=i?h-rows[mi[i]].p:256-h;}
    best=(3128*18-j-F)/108+1;
    testplane(0,0);
    if(j+F+best*108>3128*18)continue;

    if(!fo)assert(!jo && g==3 && ((!r.i && !r.p) || (r.i==1 && r.p==64)));
    if(g!=3&&x!=3){
      assert(fo);indep++;
      if(g==21)assert(minj>=80*504);
      if(g==22)assert(minj>=72*504&&best>=28);
      if(g==30){
        for(auto &v:vs){
          int jj=strongj(r,p,q,jo,v),ff=max({F,v.f,refined(r,p,q,fo,v)});
          if(jj+ff+v.pa<=3128*18)
            if(!jo){assert(jj>=90*504 || jj+ff>=111*504);}
            else {
              int t=10*v.ii[4]+v.kk[4];
              assert(t==23||t==32||t==33);
            }
        }
      }
    }
    ct[jo+fo/2]++;
    cout<<(jo+fo/2)<<" "<<g<<" "<<x<<" "<<y<<" "<<r.str()<<" "<<p.str()<<" "<<q.str()<<"\n";
   }
 }
 }
 assert(ct[0]==95 && ct[1]==105 && ct[2]==0 && ct[3]==33 && indep==10);
 cout<<"Independent residual free polars "<<indep<<"\n";
 for(int i=0;i<4;i++)cout<<"Class "<<i<<" rows "<<ct[i]<<"\n";
}
