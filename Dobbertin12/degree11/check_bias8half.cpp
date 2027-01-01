// Biased J8, weight 512 of T+M. Graph routine adapted from check_biascells.cpp.
// Compile with g++ -std=c++17 -O3 -march=native, assertions enabled.
#include <bits/stdc++.h>
using namespace std;

int wt(int x){return __builtin_popcount(x);}
int id(int i,int j){return i*(i-1)/2+j;} // i>j
int edge(int g,int i,int j){return g>>id(max(i,j),min(i,j))&1;}

// Smallest adjacency mask among orders with nondecreasing degree.
int canon(int a,int n){
  int d[8]={};
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(edge(a,i,j)){d[i]++;d[j]++;}
  int s[8];
  copy(d,d+n,s);
  for(int i=1;i<n;i++)for(int j=i;j>0&&s[j-1]>s[j];j--)swap(s[j],s[j-1]);
  int v[8],best=INT_MAX;
  auto visit=[&](auto&& visit,int i,int used,int g)->void{
    if(g>=best)return;
    if(i==n){best=g;return;}
    for(int b=0;b<n;b++)if(!(used>>b&1)&&s[i]==d[b]){
      int h=g;
      for(int j=0;j<i;j++)h|=edge(a,b,v[j])<<id(i,j);
      v[i]=b;
      visit(visit,i+1,used|(1<<b),h);
    }
  };
  visit(visit,0,0,0);
  return best;
}

set<int> graphs(){
  set<int> reps={0};
  for(int n=2;n<=8;n++){
    set<int> next;
    for(int b:reps)for(int c=0;c<1<<(n-1);c++)
      next.insert(canon(b|(c<<id(n-1,0)),n));
    swap(reps,next);
  }
  assert(reps.size()==12346);
  return reps;
}

void transform(int *v){
  for(int i=1;i<256;i*=2)for(int j=0;j<256;j+=2*i)for(int k=0;k<i;k++){
    int x=v[j+k],y=v[j+k+i];
    v[j+k]=x+y;
    v[j+k+i]=x-y;
  }
}


int parity(int i){return __builtin_parity(i);}

long groups=0, tests=0, wt40=0, wt80=0, dwords=0, marked=0;
int excess640=INT_MIN, excessOdd=INT_MIN, slackMarked=INT_MIN;
int allowance(int n,int ell){
  return 152*n+63232-112*560-16*ell-96*512;
}

// W nonzero. Y[u] transforms [L=u]. X[u] signs this set by b+g.
void nonzero(int X[2][256],int Y[2][256]){
  for(int a=1;a<256;a++){
   int weights[2][2][256],spectrum[2][2][256],size[2][2],mw[2][2];
   for(int u:{0,1})for(int v:{0,1}){
    size[u][v]=(Y[u][0]+(v?-1:1)*Y[u][a])/2;
    int peak=0;
    for(int i=0;i<256;i++){
     int H=(X[u][i]+(v?-1:1)*X[u][i^a])/2;
     spectrum[u][v][i]=H;peak=max(peak,abs(H));
     weights[u][v][i]=(size[u][v]-abs(H))/2;
    }
    mw[u][v]=(size[u][v]-peak)/2;
   }
   for(int j:{0,1})for(int r:{0,1,2,3}){
    int ell=r==0?480:r==1?544:512;
    int s[4],z[4],p=0,w=0;
    for(int i=0;i<4;i++){
     s[i]=r==1||(r==2&&(i&1))||(r==3&&!(i&1));z[i]=j^(i==3);
     p+=size[s[i]][1-z[i]];w+=mw[s[i]][z[i]];
    }
    int n=2*p-512+ell;
    assert(n==496||n==528);
    int B=allowance(n,ell)-192*44;
    if(w*224>B)continue;
    groups++;
    vector<int> sol[4];int cap=B/224;

    int wt[4][256];
    for(int i=0;i<4;i++){
     for(int f=0;f<256;f++){
      int k=wt[i][f]=weights[s[i]][z[i]][f]-mw[s[i]][z[i]];
      if(f<(f^a)&&k<=cap-w)sol[i].push_back(f);
     }
     sort(sol[i].begin(),sol[i].end(),[&](int f,int g){return wt[i][f]<wt[i][g];});
    }
    for(int i:sol[0]){
     for(int l:sol[1]){
      int x0=w+wt[0][i]+wt[1][l];
      if(x0>cap)break;
      if(r<2){if(i>l)continue;}
      for(int m:sol[2]){
       int x1=x0+wt[2][m];if(x1>cap)break;
       if((r>=2?i:l)>m)continue;
       int addr[]={i,l,m,i^l^m};
       int k=x1+wt[3][addr[3]];
      if(224*k>B)continue;
      tests++;
      int f[2]={};
      for(int h=0;h<256;h++){
       int x[4];for(int t=0;t<4;t++)x[t]=spectrum[s[t]][1-z[t]][h^addr[t]];
       for(int t:{0,1}){
        int g0=x[0]+x[1],g1=x[0]-x[1],g2=x[2]+(t?-1:1)*x[3],g3=x[2]-(t?-1:1)*x[3];
        f[t]+=max(0,abs(g0+g2)-16)+max(0,abs(g0-g2)-16)+max(0,abs(g1+g3)-16)+max(0,abs(g1-g3)-16);
       }
      }
      int delta=64*p-4*max(f[0],f[1]);

       int gap=B-224*k-delta-192*max(4,40-k);
       excess640=max(excess640,gap);
       assert(gap<0);
      }
     }
    }
   }
  }
}
using Table=array<int,1024>;
void walsh(Table& v){
 for(int i=1;i<1024;i*=2)for(int j=0;j<1024;j+=2*i)for(int k=0;k<i;k++){
    int x=v[j+k],y=v[j+k+i];
    v[j+k]=x+y;v[j+k+i]=x-y;
 }
}
int penalty(Table v,int p){
 walsh(v);
 int d=64*p;
 for(int a:v)d-=4*max(0,abs(a)-16);
 return d;
}
void inspect(int g,int f[256],int s[4],int sl[4],int d){
 ++dwords;
 Table D,M,F;
 int ell=0, ymax=0;
 for(int y=0;y<4;y++){
  int row=0;
  for(int x=0;x<256;x++){
    int j=x+256*y;
    M[j]=(wt(x)>>1&1)^s[y];ell+=M[j];
    F[j]=f[x]^parity(sl[y]&x)^(sl[y]>>8);
    D[j]=F[j]&(1-M[j]);row+=D[j];
  }
  ymax=max(ymax,row);
 }
 assert(accumulate(D.begin(),D.end(),0)==d);
 // For a marked label use just the Hamming weight of the alpha mask.
 int cap=allowance(528,ell)-32*(6*d+7*64-7*ymax);
 if(cap>=0){
  ++marked;
  assert(d==40 && ell==480);
  for(int h=1;h<=8;h++)for(int bit:{0,1})for(int label:{0,3})for(int a=0;a<512;a++){
   Table v;
   int p=0;
   for(int i=0;i<1024;i++){
    int y=i>>8;
    int R=parity(i&((1<<h)-1))^bit^(y==3);
    int t=D[i]^((y==label)&&(parity((i&255)&a)^(a>>8)));
    v[i]=R*(1-M[i])*(1-2*t);
    p+=abs(v[i]);
   }
   int rem=cap-penalty(v,p);
   slackMarked=max(slackMarked,rem);assert(rem<0);
  }
 }
 // No marked labels.
 for(int a=1;a<256;a++)for(int bit:{0,1}){
  Table v,u;
  int p=0,n=0,k=0,active=0;
  for(int i=0;i<1024;i++){
   int Q=i>=768,R=Q^bit^parity(i&a),T=R^M[i];
   n+=T;p+=T*(1-M[i]);k+=D[i]*(1-R);
   v[i]=T*(1-M[i])*(1-2*D[i]);
   u[i]=T*M[i]*(1-2*(F[i]^Q));active+=abs(u[i]);
  }
  int rem=allowance(n,ell)-192*d-32*k-penalty(v,p);
  if(rem<0)continue;
  if(d==40){
   ++wt40;
   assert(ell==480);
   for(int i=0;i<1024;i++){
    int w=wt(i&255),b=(w<=2 || w>=7);
    assert(D[i]==b*(1-M[i]));
   }
  }else{
   ++wt80;assert(d==80);
   walsh(u);int left=36*active;
   for(int i:u)left-=abs(i);
   int gap=rem-4*left;
   excessOdd=max(excessOdd,gap);assert(gap<0);
  }
 }
}
void scan(int g){
 int X[2][256],Y[2][256],f[256];
 for(int x=0;x<256;x++){
  int b=wt(x)<=2||wt(x)>=7;
  for(int i=1;i<8;i++)if(x>>i&1)b^=parity((g>>id(i,0))&((1<<i)-1)&x);
  f[x]=b;
  for(int j:{0,1}){
   Y[j][x]=(wt(x)>>1&1)==j;
   X[j][x]=Y[j][x]*(1-2*b);
  }
 }
 for(int i:{0,1})transform(X[i]),transform(Y[i]);
 nonzero(X,Y);
 vector<pair<int,int>> cost[2];
 for(int i:{0,1}){
  int n=136-16*i;
  for(int j=0;j<512;j++)cost[i].push_back({(n-(1-2*(j>>8))*X[i][j&255])/2,j});
  sort(cost[i].begin(),cost[i].end());
 }
 for(int r:{0,1,2,3}){
  int s[4],sl[4],ell=r==0?480:r==1?544:512;
  for(int i=0;i<4;i++)s[i]=(r==1 || (r==2&&(i&1))||(r==3&&!(i&1)));
  auto dfs=[&](auto&&dfs,int h,int tot,int x)->void{
   if(h==4){inspect(g,f,s,sl,tot);return;}
   int mi=0;for(int i=h+1;i<4;i++)mi+=cost[s[i]][0].first;
   for(auto [w,j]:cost[s[h]]){
    if(192*(tot+mi+w)>allowance(528,ell))break;
    if(h==3&&((x^j)&255))continue;
    sl[h]=j;dfs(dfs,h+1,tot+w,x^j);
   }
  };
  dfs(dfs,0,0,0);
 }
}
int main(){
 for(int g:graphs())scan(g);
 cout<<"Nonzero W, initial groups, trials and largest slack: "<<groups<<" "<<tests<<" "<<excess640<<"\n";
 cout<<"Zero W, words, marked candidates and largest slack: "<<dwords<<" "<<marked<<" "<<slackMarked<<"\n";
 cout<<"Unmarked, passing d=40, d=80 and odd-channel slack for d=80: "<<wt40<<" "<<wt80<<" "<<excessOdd<<"\n";
 assert(groups==653728 && tests==1140773); assert(dwords==118 && marked==2 && wt40==1020 && wt80==80);
}
