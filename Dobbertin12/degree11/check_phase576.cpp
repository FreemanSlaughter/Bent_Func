#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;int dim,N,M;
int first(U n){return __builtin_ctzll(n);}
int par(int n){return __builtin_parity(n);}
int wt(int n){return __builtin_popcount(n);}
int T[512],H[36][512],countR,countP;
vector<int>cuts[4], cubic;
using map0=array<int,9>;
map0 id;
int act(map0 const&A,int m){int y=0;for(;m;m&=m-1)y^=A[first(m)];return y;}
map0 compose(map0 const&A,map0 const&B){
 map0 r={};for(int i=0;i<dim;i++)r[i]=act(A,B[i]);return r;
}
vector<map0> G;
U mono(int a,int b){
 U m=0;
 for(;a;a&=a-1){
  int i=first(a);
  for(int z=b;z;z&=z-1){
   int j=first(z);if(i==j)continue;
   m^=1ull<<(max(i,j)*(max(i,j)-1)/2+min(i,j));
  }
 }
 return m;
}
int kfreq[4][6]={};int nb[4][6]={};
void test(int k,const vector<int>&v,U g){
 ++countR;kfreq[k][v.size()]++;
 int r[2048];
 for(int x=0;x<N;x++){
  int q=T[x];for(U m=g;m;m&=m-1)q^=H[first(m)][x];
  int a=0;
  for(int i=0;i<int(v.size());i++)a|=par(v[i]&x)<<(i+2*k);
  for(int y=0;y<2048/N;y++){
   int h=q^par(a&y)^par(y&(y>>1)&((1<<(2*k))-1)&21);
   r[x+N*y]=1-2*h;
  }
 }
 for(int t=1;t<2048;t*=2)for(int i=0;i<2048;i+=2*t)for(int j=i;j<i+t;j++){
  int a=r[j],b=r[j+t];r[j]=a+b;r[j+t]=a-b;
 }
 int c[129]={},a=0,left=1151;
 for(int h:r){assert(h%16==0);c[abs(h)/16]++;}
 for(int i=128;i;i--){int b=min(c[i],left);a+=b*i;left-=b;}
 if(a<8*(32+254+36))return;
 countP++;nb[k][v.size()]++;
 cout<<k<<' '<<g;
 for(int h:v)cout<<' '<<h;
 cout<<":";
 for(int i=128;i;i--)if(c[i])cout<<' '<<i<<'.'<<c[i];
 cout<<":";
 for(int h=0;h<int(cuts[0].size());h++){
  int i=cuts[0][h],j=cuts[1][h],A=1-2*cuts[2][h],B=1-2*cuts[3][h],done=0,u[4]={};
  for(int x=0;x<2048&&done<4;x++){
   int t=r[x],s=A*r[x^i],p=B*r[x^j],q=A*B*r[x^i^j],f[4]={t+s+p+q,t-s+p-q,t+s-p-q,t-s-p+q};
   for(int z=0;z<4;z++)if(!u[z]&&f[z]){assert(wt(abs(f[z]))==1);u[z]=11-first(abs(f[z]));done++;}
  }
  assert(done==4);cout<<' ';for(int val:u)cout<<val;
 }
 cout<<'\n';
}
U basis(vector<int>v){
 int p[9]={};
 for(int x:v)while(x){
  int j=31-__builtin_clz(x);
  if(!p[j]){p[j]=x;break;}
  x^=p[j];
 }
 U c=0;
 for(int i=0;i<dim;i++)if(p[i]){
   for(int j=0;j<i;j++)if(p[i]>>j&1)p[i]^=p[j];
   c=N*c+p[i];
 }
 return c;
}
mt19937 gen(773);
struct lookup {
 int g[3][512];
 int apply(int x){return g[0][x&511]^g[1][(x>>9)&511]^g[2][x>>18];}
};
void orbit(int k,vector<int>v,unordered_set<U>&done){
 U x=basis(v);
 if(done.count(x))return;
 done.insert(x);
 vector<U> q={x};vector<map0>s={id},inv={id};
 unordered_map<U,int> ind={{x,0}};
 vector<map0>sym;
 for(unsigned t=0;t<q.size();t++){
  for(auto &p:G){
   vector<int>w;for(U h=q[t];h;h>>=dim)w.push_back(act(p,h&(N-1)));
   U a=basis(w);
   if(done.insert(a).second){
    ind[a]=q.size();q.push_back(a);s.push_back(compose(p,s[t]));inv.push_back(compose(inv[t],p));
   }else if(sym.size()<512){
    map0 f=compose(compose(inv[ind.at(a)],p),s[t]);
    if(f!=id)sym.push_back(f);
   }
  }
 }
 U piv[36]={};
 auto red=[&](U a){
  for(int j=0;j<M;j++)if(a>>j&1)a^=piv[j];
  return a;
 };
 auto add=[&](U a){a=red(a);if(a)piv[first(a)]=a;};
 for(int y:v)for(int j=1;j<N;j*=2)add(mono(y,j));
 for(int z=1;z<N;z*=2){
   U f=0;for(int m:cubic)if(m&z){int h=m^z;f^=mono(h&-h,h^(h&-h));}add(f);
 }
 vector<int>cols;for(int j=0;j<M;j++)if(!piv[j])cols.push_back(j);
 assert(cols.size()<=27);
 auto pack=[&](U a){int r=0;for(int i=0;i<cols.size();i++)r|=((a>>cols[i])&1)<<i;return r;};
 vector<lookup> maps;
 for(int i=0;i<10&&sym.size();i++){
  map0 p=id;for(int t=0;t<16;t++)p=compose(sym[gen()%sym.size()],p);
  lookup f;
  for(int j=0;j<3;j++){
   auto z=f.g[j];z[0]=0;
   for(int b=1;b<512;b++){
    int c=j*9+first(b);U m=0;
    if(c<cols.size()){
     int u=0,w=cols[c];while(w>=u)w-=u++;
     m=red(mono(p[u],p[w]));
    }
    z[b]=z[b&(b-1)]^pack(m);
   }
  }
  maps.push_back(f);
 }
 vector<bool> seen(1<<cols.size());
 int sat=0;
 for(int m=0;m<seen.size();m++){
  if(!seen[m]){
   U a=0;
   for(int i=m;i;i&=i-1)a^=1ull<<cols[first(i)];
   test(k,v,a);
   vector<int> qq={m};seen[m]=true;
   for(unsigned t=0;t<qq.size();t++)for(auto &f:maps){
    int y=f.apply(qq[t]);
    if(!seen[y]){seen[y]=true;qq.push_back(y);}
   }
   sat+=qq.size();
  }
 }
 assert(sat==seen.size());
}
void go(int k,int l,vector<int>&v,vector<int>&u,unordered_set<U>&done){
 if(v.size()==l){orbit(k,v,done);return;}
 for(int i=(v.empty()?1:v.back()+1);i<N;i++){
  bool ok=true;
  for(int a:u)if((a^i)<i){ok=false;break;}
  if(!ok)continue;
  int n=u.size();for(int j=0;j<n;j++)u.push_back(u[j]^i);v.push_back(i);go(k,l,v,u,done);v.pop_back();u.resize(n);
 }
}
int main(){
 ios_base::sync_with_stdio(false);cin.tie(nullptr);
 for(int i=0;i<9;i++)id[i]=1<<i;
 int n;cin>>dim>>n;N=1<<dim;M=dim*(dim-1)/2;
 for(int i=dim;i<9;i++)id[i]=0;
 for(int i=0;i<n;i++){
  int m;cin>>m;if(wt(m)==3)cubic.push_back(m);
  for(int x=0;x<N;x++)T[x]^=(x&m)==m;
 }
 for(int x=0;x<N;x++){
  int j=0;for(int a=0;a<dim;a++)for(int b=0;b<a;b++)H[j++][x]=(x>>a)&(x>>b)&1;
 }
 cin>>n;while(n--){
  int t,r;cin>>t>>r;map0 p=id;
  for(int j=0;j<dim;j++)if(t>>j&1)p[j]^=r;
  assert(compose(p,p)==id);
  G.push_back(p);
 }
 cin>>n;while(n--)for(int j=0;j<4;j++){
  int m;cin>>m;cuts[j].push_back(m);
 }
 for(int k=0;2*k<=11-dim;k++)for(int l=max(0,9-dim-2*k);l<=11-dim-2*k;l++){
  unordered_set<U>done;
  vector<int>v,w={0};go(k,l,v,w,done);
  U p=1,d=1;for(int i=0;i<l;i++)p*=N-(1<<i),d*=(1<<l)-(1<<i);assert(done.size()==p/d);
  cerr<<k<<' '<<l<<" count "<<kfreq[k][l]<<' '<<nb[k][l]<<endl;
 }
 cerr<<"all cases "<<countR<<' '<<countP<<endl;
}
