// Rank eight, weight 1024, one varying matrix coordinate, F attaining zero.
// Compile with g++ -O3 -std=c++17. Pipe in the output of check_bal_line.cpp.
// Keep assertions enabled. See detline1024.md.
#include<bits/stdc++.h>
using namespace std;
using W=unsigned long long;
constexpr int N=1<<21;
int Q,Cid[128],U[21],M[21][21],fk[35];W G[21][21],C;
int par(int a){return __builtin_parity(a);}
int lo(int a){return __builtin_ctz(a);}
int l64(W a){return __builtin_ctzll(a);}
int bits(int a){return __builtin_popcount(a);}
int wedge(int a,int b){int v=0;for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)v^=M[lo(x)][lo(y)];return v;}
int trans(int a,int v){return a^(par((((v&21)<<1)^((v&42)>>1))&a)?v:0);}
int ops[128][21];
int root[N];
int findr(int i){while(root[i]!=i)i=root[i]=root[root[i]];return i;}
W mul(int a,int b){W v=0;for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)v^=G[lo(x)][lo(y)];return v;}
W sq(int a){W v=0;for(int x=a;x;x&=x-1)v^=mul(x&-x,x&(x-1));return v;}
int remap[N];
int hr(int a){
 int p[7]={},r=0;for(int i=a;i;i&=i-1){int q=U[lo(i)],v=lo(q);p[v]^=q-(1<<v);p[lo(q-(1<<v))]^=1<<v;}
 int t[7]={};for(auto x:p)while(x){if(!t[lo(x)]){t[lo(x)]=x;r++;break;}x^=t[lo(x)];}return r/2;
}
int code[N];

// A seven-variable quartic has its independent affine evaluation rows
// in the radical of their Gram form on the support.
int lut[3][4096][7];
int gram(W a){
 if(!a)return 0;
 int p[21]={},r=0;
 const int *x=lut[0][a&4095],*y=lut[1][(a>>12)&4095],*z=lut[2][a>>24];
 for(int i=0;i<7;i++){
   int b=x[i]^y[i]^z[i];
   while(b){
    int& q=p[lo(b)]; if(!q){q=b;r++;break;} b^=q;
   }
 }
 return 2*(r+1);
}
void init(){
 int u=0,v=0;
 for(int i=1;i<128;i++)if(bits(i)==2){Cid[i]=u;U[u++]=i;}else if(bits(i)==4){Cid[i]=v;fk[v++]=127^i;}
 for(int i=0;i<21;i++)for(int j=0;j<21;j++)if(!(U[i]&U[j]))G[i][j]=1ull<<Cid[U[i]|U[j]];
 for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(i!=j)M[i][j]=1<<Cid[(1<<i)|(1<<j)];
 Q=(1<<Cid[3])^(1<<Cid[12])^(1<<Cid[48]);C=sq(Q);
 for(int j=0;j<3;j++)for(int t=1;t<(j==2?2048:4096);t++){
   int rem=fk[12*j+lo(t)];
   for(int i=0;i<7;i++) lut[j][t][i]=lut[j][t&(t-1)][i]^((rem>>i&1)?1<<Cid[rem^(1<<i)]:0);
 }
 iota(root,root+N,0);
 for(int a:{1,2,4,8,16,32,5,20,64}){
  for(int i=0;i<21;i++){
   auto f=[&](int x){return a==64?(x==64?65:x):trans(x,a);};
   int e=U[i]&-U[i];ops[a][i]=wedge(f(e),f(U[i]^e));
  }
  for(int i=1;i<N;i++){
    int t=remap[i]=remap[i&(i-1)]^ops[a][lo(i)];
    int l=findr(i),m=findr(t);if(l!=m)root[max(l,m)]=min(l,m);
  }
  assert(remap[Q]==Q);
 }
 for(int i=0;i<N;i++)code[i]=hr(i);
 for(int i=0;i<N;i++)if(i<(i^Q)){int a=code[i],b=code[i^Q];code[i]=10*a+b;code[i^Q]=10*b+a;}
}
int B(int x){return bits(x)<=2||bits(x)>=7;}
int q(int x){return bits(x)/2&1;}
int pp(int x,int y){return q(x)^q(y)^q(x^y);}
int best8[34];
// Minimum word on each hyperplane, followed by arbitrary quadratic corrections.
void hyper(){
 unsigned char data[16][128];
 for(int s=1;s<=8;s++){
   int t=(1<<s)-1;
   int v[7]={};
   vector<int> g;
   for(int y=2;y<256;y*=2)g.push_back(y^(par(y&t)?1:0));
   for(int j=0;j<3;j++){
     int a=0,b=0;
     for(int p:g)for(int r:g)if(pp(p,r))a=p,b=r;
     v[2*j]=a;v[2*j+1]=b;
     vector<int> h;
     for(int p:g)if(p!=a && p!=b)h.push_back(p^(pp(p,b)?a:0)^(pp(p,a)?b:0));
     g.swap(h);
   }
   assert(g.size()==1);v[6]=g[0];
   int visited[256]={};
   for(int x=0;x<128;x++){
     int p=0;for(int e=x;e;e&=e-1)p^=v[lo(e)];
     assert(!visited[p]++ && !par(p&t));
   }
   for(int x=0;x<7;x++)for(int y=x+1;y<7;y++)
     assert(pp(v[x],v[y])==(x/2==y/2));
   for(int l=0;l<2;l++){
    int ct=0;
    for(int x=0;x<128;x++){
      int p=l;
      for(int e=x;e;e&=e-1)p^=v[lo(e)];
      data[2*s-2+l][x]=B(p);ct+=B(p);
    }
    assert(16<=ct && ct<=30);
   }
 }
 alignas(64) static short F[128][16],G[21][128];
 for(int k=0;k<21;k++)for(int x=0;x<128;x++)G[k][x]=(x&U[k])==U[k]?-1:1;
 int best[34][16]={};
 for(int i=0;i<N;i++){
   int z=i^(i>>1);
   if(i)for(int x=0;x<128;x++)for(int j=0;j<16;j++)data[j][x]^=G[lo(i)][x]<0;
   for(int j=0;j<16;j++)for(int x=0;x<128;x++)F[x][j]=data[j][x]?-1:1;
   for(int h=1;h<128;h*=2)for(int x=0;x<128;x+=2*h)for(int y=x;y<x+h;y++)for(int j=0;j<16;j++){int a=F[y][j],b=F[y+h][j];F[y][j]=a+b;F[y+h][j]=a-b;}
   for(int x=0;x<128;x++)for(int j=0;j<16;j++)best[code[z]][j]=max(best[code[z]][j],abs(F[x][j]));
 }
 for(int t=0;t<34;t++)if(best[t][0]){
  best8[t]=64-*max_element(best[t],best[t]+16)/2;
  cout<<t<<":"<<best8[t]<<" ";
 }
 cout<<endl;
}
int weight6(W X,int R){
 for(int i=0;i<7;i++){
  int c=0;
  for(int k=R;k;k&=k-1)if(!(U[lo(k)]&(1<<i)))c^=X>>Cid[127^U[lo(k)]^(1<<i)]&1;
  if(c)return 2;
 }
 return 0;
}
using Row=array<int,6>;
Row val[34][34][34];
vector<int> types={3,12,13,21,22,23,30,31,32,33};
bool ok(int a,int b,int c){return val[a][b][c][0]<99;}
// Six exterior bounds for every compatible type triple.
void eq(){
 for(int a:types)for(int b:types)for(int c:types)val[a][b][c].fill(99);
 int reps=0;
 for(int r=0;r<N;r++)if(root[r]==r){
   reps++;
   W sr=sq(r);W list1[21],list2[21];
   for(int i=0;i<21;i++){list1[i]=mul(r,1<<i);list2[i]=mul(Q,1<<i);}
   W x=0,y=C;
   for(int i=0;i<N;i++){
    if(i){x^=list1[lo(i)];y^=list2[lo(i)];}
    int t=i^(i>>1);
    auto &b=val[code[r]][code[t]][code[t^r]];
    if((i&65535)==1023)assert(mul(r,t)==x && (C^mul(Q,t))==y);
    if(b[0]>8)b[0]=min(b[0],gram(x^C));else if(x==C)b[0]=0;
    if(b[1]>8)b[1]=min(b[1],gram(x^sr));else if(x==sr)b[1]=0;
    if(b[2]>8)b[2]=min(b[2],gram(x^sr^C));else if(x==(sr^C))b[2]=0;
    if(b[3]>8)b[3]=min(b[3],gram(y));else if(!y)b[3]=0;
    if(b[4]>0)b[4]=min(b[4],weight6(y,r));
    if(b[5]>0)b[5]=min(b[5],weight6(y,r^Q));
   }
 }
 assert(reps==23);
}
int m[]={0,32,48,56};
int i(int x){return x/10;}
int k(int x){return x%10;}
int chord(int t){
 int r=0;
 for(int a=0;a<=16;a+=2)if(a*a<=t&&(a+4)*(a+4)>=t)r=max(r,(128*(t+a*(a+4))+2*a+3)/(2*a+4));
 return max(0,16*t-r);
}
int ceiling(int x,int y){
 int a=0;
 for(int j=32768;j;j/=2)if(1LL*(a+j)*(a+j)*y<=x)a+=j;
 return a+(1LL*a*a*y<x);
}
// Subtract the two Cauchy terms rounded up separately.
int jensen(int s,int n,int e,int u,int h,int v){
 if(!s)return 0;
 int size=u==3&&h==3?128/s:min(128,(1<<(2*i(h)))+(1<<(2*i(v))));
 int r=max(0,s-2*e);
 if(128*r*r<=s*n*size)return 0;
 return max(0,16*n-ceiling(128*size*r*r,s)-ceiling(128*(128-size)*(s*n-r*r),s));
}
int zeroJ(int u,int h,int v){
 int ans=max(16,(m[i(u)]+m[i(h)]+m[i(v)])/4);
 for(int a:{u,h,v})if(a==12)ans=max(ans,22);else if(a==13)ans=max(ans,24);else if(a==30)ans=max(ans,30);
 using T=array<int,3>;
 T p={u,h,v};sort(p.begin(),p.end());
 if(p==T{12,13,13})ans=max(ans,29);
 if(p==T{12,13,23} || p==T{13,13,22})ans=max(ans,31);
 if(i(p[0])==1&&i(p[2])==1)ans=max(ans,28);
 return ans;
}
// Case R=0. The minimization over the two inactive error counts
// is separate from the choice of auxiliary polar Y.
int price(int p0,int p1,int u,int h,int v){
 int z=zeroJ(u,h,v),d=val[u][h][v][0];
 int j=z+32+d/2;
 if(min({u,h,v})==3)j=max(j,min(55+best8[max({u,h,v})]/2,59+z/2));
 int n=128-p0+p1,s=128-p0,l=128-p1;
 int I=56*j+14*(p0+p1);
 if(I+chord(n)>6256)return I+chord(n);
 int c=1<<i(h),a=1<<i(v),b=1<<k(h),f=1<<k(v);
 int c0=max(16*s-64*(c+a),18*s-128*c-256),c1=18*l-64*(c+a+b+f);
 int e0=val[u][h][v][p0?4:3],e1=val[u][h][v][p1?5:3];
 if(p0==64&&u==3&&h==3)e0=4;
 int table[257];
 fill(table,table+257,100000);
 for(int x=e0;x<=s;x++){
  int g=max({0,c0-36*x,chord(n),jensen(s,n,x,u,h,v)});
  for(int y=e1;y<=l;y++)if(x+y>=2){
   int cost=I+28*(x+y)+g+max(0,c1-36*y);
   table[x+y]=min(table[x+y],cost);
  }
 }
 int best=100000;
 for(int y:types)for(int A:types)if(ok(u,y,A))
 for(int B:types)if(ok(h,y,B)&&ok(v,A,B))
 for(int D:types)if(ok(u,B,D)&&ok(h,A,D)&&ok(v,y,D)){
   int o0=max(0,(m[i(y)]+m[i(A)]-p0)/2);
   int o1=max(0,(m[i(D)]+m[k(B)]-p1)/2);
   int nu=val[u][y][A][1];
   int base=max(2,val[u][h][v][4]+val[u][h][v][5]);
   if(u==3&&p0==128)base+=8;
   int t1=val[u][y][A][1]+val[u][B][D][2];
   int t2=val[h][y][B][2]+val[h][A][D][1];
   int t3=val[v][y][D][1]+val[v][B][A][2];
   int z0=max(0,(m[i(y)]+m[i(A)]+m[i(B)]+m[i(D)])/4-z);
   int z1=(max(0,t1-d)+max(0,t2-d)+max(0,t3-d)+2)/4;
   int Z=max(0,z0+z1-(3*(j-z-32-d/2)+1)/2);
   for(int e=0;e<=256;e++)if(table[e]<=6256){
     int X=max(base,o0+max(o1,nu)-e);
     if(u==3&&h==3&&p0==64)X=max(X,min(6,16-e));
     best=min(best,table[e]+24*(X+Z));
   }
 }
 return best;
}
// R supported on a six-flat in class t.
int sym(int u,int h,int v,int p0,int p1,int q0,int q1,int t){

 int z=zeroJ(u,h,v),d=val[u][h][v][0];
 int j= min(z+48,64+(m[max(0,i(u)-1)]+m[max(0,i(h)-1)]+m[max(0,i(v)-1)])/8+d/2);
 j=max(j,min(z+48,68+d/2));
 if(u==3&&h==3)j=max(j,66);
 if((!t&&p1!=q1)||(t&&p0!=q0))return 99999;
 if(abs((t?p1:p0)-(t?q1:q0))>64)return 99999;
 int s=128-(p0+q0+(t?0:64))/2,l=128-(p1+q1+(t?64:0))/2;
 if(s<0||l<0||s>128||l>128)return 99999;
 int n=s+128-l-(t?64:0);
 int c=1<<i(h),a=1<<i(v),b=1<<k(h),f=1<<k(v);
 int c0=max(16*s-64*(c+a),18*s-128*c-256),c1=18*l-64*(c+a+b+f);
 int e0=t?val[u][h][v][p0?4:3]:0,e1=t?0:val[u][h][v][p1?5:3];
 int act=max(4,val[u][h][v][4]*2+val[u][h][v][5]*2);
 if((t?k(u):i(u))>=2)act=max(act,16);
 if(!t&&u==3&&h==3)act=max(act,8);
 int extra=max(28*e1,7*c1/9)+max(28*e0+chord(n),7*c0/9);
 return 56*j+14*(256-s-l)+12*act+extra;
}
int main(){
 init();hyper();eq();
 string s;int n=0,nt=0,opens=0,near=999999;
 while(getline(cin,s)){
  if(s.rfind("0 ",0))continue;
  istringstream in(s);
  int f,g,u,w; string x,y,z;
  in>>f>>g>>u>>w>>x>>y>>z;
  assert(in&&g==3&&w==u);
  int r=stoi(x.substr(0,2)),p=stoi(y.substr(3)),a=stoi(y.substr(y.rfind('.')+1)),q=stoi(z.substr(3)),b=stoi(z.substr(z.rfind('.')+1));
  int p0=(p+a-128)/2,p1=p-p0,q0=(q+b-128)/2,q1=q-q0;
  n++;nt+=r!=4;
  for(int h:types)for(int v:types)if(h<=v && ok(u,h,v)){
    int cost=999999;
    if(r==4)cost=max(price(p0,p1,u,h,v),price(p0,p1,u,v,h));
    else for(int t:{0,1})cost=min(cost,max(sym(u,h,v,p0,p1,q0,q1,t),sym(u,v,h,p0,p1,q0,q1,t)));
    if(cost<=6256)cout<<s<<" | "<<h<<","<<v<<" price "<<cost<<endl,opens++;
    near=min(near,cost);
  }
 }
 cout<<"Rows "<<n<<" (R nonzero "<<nt<<") open "<<opens<<" floor "<<near<<endl;
 assert(n==95&&nt==30&&!opens&&near==6270);
 return 0;
}
