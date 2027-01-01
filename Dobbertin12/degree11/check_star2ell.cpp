#include<bits/stdc++.h>
using namespace std;
int x[4],p[64],affs[32],t[4],jt[64],ae[4];
int wt(int x){return __builtin_popcount(x);}
vector<int> span(vector<int> A){
 vector<int>B={0};for(int a:A)if(find(B.begin(),B.end(),a)==B.end()){int k=B.size();for(int i=0;i<k;i++)B.push_back(B[i]^a);}
 return B;
}
int Q;
map<array<int,4>,vector<unsigned char>> cache;
int canon(int a,int b){auto v=span({a,b});sort(v.begin(),v.end());int r=0;for(int u:v)r=(r<<4)|u;return r;}
vector<unsigned char>& calc(int a,int u,int w){
 auto key=array<int,4>{Q,a,u,w};auto &reg=cache[key];if(reg.size())return reg;
 reg.resize(1<<20);
 map<int,pair<array<int,4096>,array<int,16>>> tab;
 for(int i=0;i<16;i++)for(int j=0;j<=i;j++){
  int q=canon(i,j);if(tab.count(q))continue;
  auto&[tar,L]=tab[q];
  auto V=span({i,j});for(int m=0;m<16;m++){L[m]=m;for(int v:V)L[m]=min(L[m],m^v);}
  vector<int>B;
  int e[4096],f[4096],g[4096];fill(e,e+4096,10000);fill(f,f+4096,10000);
  for(int m=0;m<4096;m++){
    int c=m&15,d=m>>4&15,k=m>>8;
    int z=L[c]+(L[d]<<4)+(L[k]<<8);
    int s=p[w]^affs[c],r=p[u]^affs[d],o=affs[k];
    for(int b=0;b<8;b++){
     int A=65535^((s^((b&1)?65535:0))|(r^((b&2)?65535:0))|(o^((b&4)?65535:0)));
     int i0=wt((~A)&(~t[a])&65535),a0=wt(A&t[a]);
     e[z]=min(e[z],7*(i0+a0));f[z]=min(f[z],7*i0+6*a0);
    }
    if(m==z){
      B.push_back(z);
      int C[32]={},best=0;
      for(int h=0;h<16;h++)if(t[a]>>h&1){
       int b=((s>>h)&1)|(((r>>h)&1)<<1)|(((o>>h)&1)<<2)|(((affs[i]>>h)&1)<<3)|(((affs[j]>>h)&1)<<4);
       best=max(best,++C[b]);
      }
      g[z]=ae[a]-best;
    }
  }
  // quotient reps linear
  for(int s:B){int co=10000;
   for(int r:B){int n=g[s^r];
       co=min(co,max(e[r]+6*n,f[r]+7*n));
   }
   tar[s]=co;
  }
 }
 for(int m=0;m<(1<<20);m++){
    int c=m&15,d=m>>4&255,e=m>>12;
    int r=(a&1)?d:e,V=a==1?e:a==2?d:d^e;
    static int can[256]={};if(!can[V])can[V]=canon(V&15,V>>4);auto&[tar,L]=tab[can[V]];
    reg[m]=tar[L[c]+16*L[r&15]+256*L[r>>4]];
 }
 return reg;
}
int price[17]={0};
// Relaxation at the zero class using equalities forced on a proposed zero set.
int C0(int u,int i,int j,int k){
 auto V=span({u,i,j,k});
 int best=1000;
 for(int h=65535^t[0];;h=(h-1)&~t[0]){
   int val=14*(16-ae[0]-wt(h));int P[16]={},nzero=0;bool good=true;
   for(int v:V){
     bool ok=false;
     for(int a:affs)if(!((p[v]^a)&h)){
       ok=true;
       int z=p[v]^a;nzero|=z;
       for(int r=0;r<16;r++)P[r]|=((z>>r&1)?~z:z)&65535;
     }
     if(!ok){good=false;break;}
   }
   if(good){int rem=t[0];while(rem){int r=__builtin_ctz(rem),grp=rem&~P[r];int n=wt(grp);rem^=grp;
        val+=(nzero>>r&1?price[n]:16*n);
   }best=min(best,val);}
   if(!h)break;
 }
 return best;
}
using row=array<int,32>;
map<array<int,4>,row>GG;
row calc2(int a,int u,int w){
 auto key=array<int,4>{Q,a,u,w};if(GG.count(key))return GG[key];
 row R;R.fill(10000);
 for(int y:affs)for(int z:affs)for(int x:affs){
  int D=x^p[w],S=y^p[u],Z=(65535^(D|S|z));
  int base=7*(wt((~Z)&(~t[a])&65535)+wt(Z&t[a]));
  for(int k=0;k<32;k++){
      int v=(k&1)?65535:0,h=(k>>1)&3,i=k>>3,c=(a&1)?h:i;
      int M= ((a==1&&i)||(a==2&&h)||(a==3&&h!=i))?65535:((D^v)|(S^((c&1)?65535:0))|(z^((c&2)?65535:0)));
      R[k]=min(R[k],base+7*wt(M&t[a])-wt(Z&M&t[a]));
  }
 }
 return GG[key]=R;
}
using Arr=array<int,256>;
map<array<int,5>,Arr> memo;
Arr classF(int a,int u,int w,int tag){
 auto key=array<int,5>{Q,a,u,w,tag}; if(memo.count(key))return memo[key];
 Arr R;R.fill(999);
 for(int y=0;y<32;y++)for(int z=0;z<32;z++)for(int x:affs){
  int D=x^p[w],S=affs[y]^p[u],V=affs[z],Z=(65535^(D|S|V));
  int base=7*(wt((~Z)&(~t[a])&65535)+wt(Z&t[a]));
  int k=tag,v=(k&1)?65535:0,h=(k>>1)&3,i=k>>3,c=(a&1)?h:i;
  int M= ((a==1&&i)||(a==2&&h)||(a==3&&h!=i))?65535:((D^v)|(S^((c&1)?65535:0))|(V^((c&2)?65535:0)));
  int var=(y&15)*16+(z&15);
  R[var]=min(R[var],base+7*wt(M&t[a])-wt((Z&M&t[a])));
 }
 return memo[key]=R;
}

map<array<int,4>,Arr>Jmemo;
Arr Jcost(int u,int i,int j,int k){
 auto id=array<int,4>{u,i,j,k};if(Jmemo.count(id))return Jmemo[id];
 Arr res;res.fill(1000);
 int req[65536]={};bool zero=j>=0;
 vector<int>sets;
 for(int r:affs)for(int s:affs)for(int t:affs){
   int Z=65535^(p[i]^r);if(zero)Z&=~((p[j]^s)|(p[k]^t));
   if(!req[Z]){sets.push_back(Z);req[Z]=1;}
   if(!zero)break;
 }
 for(int a=0;a<32;a++)for(int b=0;b<32;b++){
   int E=(65535^((p[u]^affs[a])|affs[b]));
   int mn=16;
   for(int Z:sets)mn=min(mn,16-wt(Z&E));
   int q=(a&15)*16+(b&15);
   res[q]=min(res[q],mn*(zero?14:7));
 }
 return Jmemo[id]=res;
}
int CJ(int u,int i,int j,int k,int r,int s,int t){
 auto a=Jcost(u,i,-1,-1),b=Jcost(u,j,-1,-1),c=Jcost(u,i^j,-1,-1),z=Jcost(u,i,j,k);
 // Restoring J zero class at a=0 is allowed: common external slopes XOR to zero so offset of class labels just translates slopes globally.
 int low=10000;
 for(int v=0;v<256;v++)low=min(low,a[r^v]+b[s^v]+c[t^v]+z[r^s^t^v]);
 return max(low,112);
}
map<array<int,6>,int>Fm;
int CF(int u,int i,int j,int k,int r,int ext=-1){
 auto key=array<int,6>{Q,u,i,j,k,r+256*(ext+1)};if(Fm.count(key))return Fm[key];
 int best=1000;
 for(int a:affs)for(int b:affs)for(int c:affs){
   int counts[32]={};
   for(int l=0;l<16;l++){
     int D=((p[i]^a)>>l&1) | (((p[j]^b)>>l&1)<<1) | (((p[k]^c)>>l&1)<<2) | (((p[u]^affs[r>>4])>>l&1)<<3) |((affs[r&15]>>l&1)<<4);
     counts[D]+=(t[0]>>l&1)?1:32;
   }
   int v=14*(16-ae[0]);
   for(int h=0;h<32;h++)v+=price[counts[h]&31];
   for(int x=0;x<32;x+=8){if(ext>=0 && x/8!=ext)continue;int n=counts[x]&31;best=min(best,v-14*(counts[x]>>5)-price[n]+16*n);}
 }
 return Fm[key]=best;
}


// Scalar class comparison with fixed external constants and zero slopes.
int exact(int a,int pol,int tag,int h){
 int mn=10000;
 for(int x:affs){
    int D=x^p[pol];
    int Z=h?0:(65535^D);
    int base=7*(wt((~Z)&(~t[a])&65535)+wt(Z&t[a]));
    int key=((a&1)?h:0)^((a&2)?h<<2:0);
    int mismatch=(tag>>1)!=key ? 65535 : D^((tag&1)?65535:0);
    mn=min(mn,base+7*wt(mismatch&t[a])-wt(mismatch&Z&t[a]));
 }
 return mn;
}
static int zpen[1<<20];
long long n1,n2,n3,n4,n5,thin,odd;
int BASE;
void finish(int u,int i,int j,int k,int J,int r,int s,int t1,int a,int b,int c){
 int Fj=CJ(u,i,j,k,r,s,t1);
 J=max(J,Fj);
 int ztag=(1^a^b^c)?6*ae[0]:0;
 int low=BASE+J+ztag+CF(u,i,j,k,r^s^t1)+classF(1,u,i,a)[r]+classF(2,u,j,b)[s]+classF(3,u,i^j,c)[t1];
 if(low>722)return;
 n4++;
 assert(u==0 && r==0 && s==0 && t1==0);
 for(int h0=0;h0<4;h0++)for(int h1=0;h1<4;h1++)for(int h2=0;h2<4;h2++)for(int h3=0;h3<4;h3++){
    int val=BASE+J+ztag+CF(0,i,j,k,0,h0)+exact(1,i,a,h1)+exact(2,j,b,h2)+exact(3,i^j,c,h3);
    if(val>722)continue;
    n5++;
    if(!h0&&!h1&&!h2&&!h3){
       // At most eight frequencies. The disjoint bound needs j+f < 21.
       assert(BASE+J>=21*28);
       thin++;
    }else{
       assert(Q==3 && i==0 && j==1 && !h0 && h1 && !h2 && !h3);
       assert(val>=708 && (J==112 || J==140));
       // Projected K on the four y v_i u_j coordinates has rank one.
       int A=(a^b)>>1,B=(a^c)>>1;
       assert((A||B) && (!A||!B||A==B));
       // The three nonzero J classes need at most four errors apiece at the lower bound.
       assert(Jcost(0,i,j,k)[0]+56==J);
       odd++;
    }
 }
}
// Exact affine coefficients once the five slopes vanish.
void intercepts(int u,int i,int j,int k,int J,int W){
 row x=calc2(1,u,i),y=calc2(2,u,j),z=calc2(3,u,i^j);
 for(int a=0;a<32;a++)for(int b=0;b<32;b++)for(int c=0;c<32;c++){
    // In the lifted pair product the extra cubic coefficient is a1*a2.
    int cap=722-BASE-J-W-((1^a^b^c)?6*ae[0]:0);
    if(x[a]+y[b]+z[c]>cap)continue;
    n3++;
    auto A=classF(1,u,i,a),B=classF(2,u,j,b),C=classF(3,u,i^j,c);
    for(int r=0;r<256;r++)if(A[r]+y[b]+z[c]<=cap)
      for(int s=0;s<256;s++)if(A[r]+B[s]+z[c]<=cap)
        for(int t1=0;t1<256;t1++)if(A[r]+B[s]+C[t1]<=cap)
           finish(u,i,j,k,J,r,s,t1,a,b,c);
 }
}
void profile(int u,int i,int j,int k,int J){
 n1++;
 int W=C0(u,i,j,k);
 auto&r1=calc(1,u,i);auto&r2=calc(2,u,j);auto&r3=calc(3,u,i^j);
 for(int m=0;m<(1<<20);m++)if(r1[m]+r2[m]+r3[m]+zpen[m]+BASE+J+W<=722){
    n2++;assert(m==0);
    intercepts(u,i,j,k,J,W);
 }
}
int main(){
 for(int n=1;n<=16;n++){int k=sqrt(n);if((k^n)&1)k--;price[n]=max(0,18*n-32*k-(32*(n-k*k)+2*k+1)/(2*k+2));}
 for(int i=0;i<4;i++)for(int j=0;j<16;j++)if(j&(1<<i))x[i]|=1<<j;
 auto vals=span({x[0],x[1],x[2],x[3],65535});copy(vals.begin(),vals.end(),affs);
 vals=span({x[0]&x[1],x[0]&x[2],x[0]&x[3],x[1]&x[2],x[1]&x[3],x[2]&x[3]});copy(vals.begin(),vals.end(),p);
 for(int q0:{0,1,2,3}){
 Q=q0; cache.clear();n1=n2=n3=n4=n5=thin=odd=0;
 int s=Q%2;
 for(int a=0;a<4;a++){
   int z=a^s;
   if(Q<2)t[a]=p[33]^((z!=0)?65535:0);
   else t[a]=p[1]^((z&1)?x[2]:0)^((z&2)?x[3]:0)^65535;
   ae[a]=wt(t[a]);
 }

BASE=12*28+7*(12+ae[0]);
 for(int m=0;m<(1<<20);m++){
   int B[32]={},best=0;
   for(int h=0;h<16;h++)if(t[0]>>h&1){
     int b=0;for(int g=0;g<20;g+=4)b=2*b+(affs[m>>g&15]>>h&1);best=max(best,++B[b]);
   }
   zpen[m]=6*(ae[0]-best);
 }
 map<vector<int>,vector<int>> cache;
 auto costs=[&](vector<int> V){
    int d=__builtin_ctz(V.size());
    sort(V.begin(),V.end());V.erase(unique(V.begin(),V.end()),V.end());V.push_back(d);
    if(cache.count(V))return cache[V];
    vector<int> base;
    for(size_t z=0;z+1<V.size();z++) {int v=V[z];
        auto A=span(base);
        if(find(A.begin(),A.end(),v)==A.end())base.push_back(v);
    }

    while(base.size()<d)base.push_back(0);
    vector<int> zz={65535};
    for(int v:base){
       static int visit[65536],stamp=0;stamp++;
       vector<int>N;
       for(int A:zz)for(int a:affs){
          int v0=A&~(p[v]^a);if(visit[v0]!=stamp){visit[v0]=stamp;N.push_back(v0);}
       }
       zz.swap(N);
    }
    vector<int> out(5,1000),par(4,1000);
    for(int A:zz){
       out[4]=min(out[4],7*(16-wt(A))*(d==5?2:1));
       for(int a=0;a<4;a++){
          int val=(a?7:14)*wt(~A&~t[a]&65535)+(a?7:16)*wt(A&t[a]);
          par[a]=min(par[a],wt(~A&t[a]));
          if(!a && val<out[a] && d==5){
             int mask= A&(65535^t[0]);
             int rhs=0;int rem=t[0]&~A;
             if(wt(mask)>=2 && rem){
              // separate labels forced by zero conditions on mask
              int P[16]={};
              for(int v:base)for(int l:affs)if(((p[v]^l)&mask)==0){
                int y=(p[v]^l)&rem;
                for(int i=0;i<16;i++)P[i]|=1<<i;
                for(int i=0;i<16;i++)if((y>>i)&1)P[i]|=(~y&rem);else P[i]|=y;
              }
              while(rem){
                 int z=__builtin_ctz(rem);int group=rem&~(P[z]^(1<<z));
                 int n=wt(group);
                 rhs+=price[n];
                 rem^=group;
              }
              val+=rhs;
             }
          }
          out[a]=min(out[a],val);
       }
    }
    for(int a=1;a<4;a++)out[a]+=6*par[a];
    for(int a=0;a<4;a++){
       int penalty=10000;
       for(int u:affs)if(wt(u)==8)penalty=min(penalty,wt(t[a]&u));
       out.push_back(6*(penalty-(a?par[a]:0)));
    }
    return cache[V]=out;
 };
 int B=28-16+ae[0];
 set<vector<int>> Ve;
 for(int i=0;i<64;i++)for(int j=i+1;j<64;j++){auto S=span({i,j});sort(S.begin(),S.end());Ve.insert(S);}Ve.insert({0});
 set<vector<int>>K;
 long long survivors[7][20]={};int low=10000;
 for(auto U:Ve){
  for(int i=0;i<64;i++){
   vector<int>V=U;for(int v:U)V.push_back(v^i);
   if(*min_element(V.begin()+U.size(),V.end())<i)continue;
   for(int j=0;j<64;j++){
    if(any_of(U.begin(),U.end(),[&](int v){return (v^j)<j;}))continue;
    vector<int> R=V;for(int v:V)R.push_back(v^j);
    auto cost=[&](int a,int w){vector<int> b=U;for(int u:U)b.push_back(u^w);while(b.size()<8){vector<int> q=b;b.insert(b.end(),q.begin(),q.end());}auto c=costs(b);return pair(c[a],c[4]);};
    auto[a1,j1]=cost(1,i);auto[a2,j2]=cost(2,j);auto[a3,j3]=cost(3,i^j);
    for(int k=0;k<64;k++){
     if(any_of(R.begin(),R.end(),[&](int v){return (v^k)<k;}))continue;
     vector<int> C=R;for(int a:R)C.push_back(a^k);while(C.size()<32){vector<int> q=C;C.insert(C.end(),q.begin(),q.end());}
     auto c=costs(C);
     int J=max(112,j1+j2+j3+max(c[4],Q<2?28:0));
     int F=c[0]+a1+a2+a3;
     if(J+F+12*28+7*B>722)continue;
     auto cost2=[&](int a,int w,int initial){
       vector<int>b=U;for(int u:U)b.push_back(u^w);while(b.size()<8){vector<int> q=b;b.insert(b.end(),q.begin(),q.end());}auto c=costs(b);
       vector<int> D=U;D.push_back(w);int price=10000;for(int v:D)for(int t0:affs)price=min(price,7*wt(p[v]^t0^t[a]));
       return pair(max(0,c[a+5]),max(0,price-initial));};
     auto [b1,e1]=cost2(1,i,a1);auto [b2,e2]=cost2(2,j,a2);auto[b3,e3]=cost2(3,i^j,a3);
     F+=min(c[5]+b1+b2+b3-max({b1,b2,b3}),e1+e2+e3);

     if(J+F+BASE<=722){
       assert(U.size()<=2);
       profile(U.back(),i,j,k,J);
     }
    }
   }
  }
 }
 cout<<"Type "<<Q<<" comparisons "<<n1<<" "<<n2<<" "<<n3<<" "<<n4<<" "<<n5
     <<" split "<<thin<<" and "<<odd<<endl;
 }
}
