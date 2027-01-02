// Ten-variable pencil models at weight 672. Orbit calculation adapted
// from phase656lo_gen.cpp. The section test uses the costs from phase576bounds.cpp.
#include<bits/stdc++.h>
using namespace std;
namespace cut9 {
#include "phase576bounds.cpp"
}
using U=uint64_t;int dim,N,D0,NSEL,CAP;U BLK;
int first(U n){return __builtin_ctzll(n);}
int par(int n){return __builtin_parity(n);}
int wt(int n){return __builtin_popcount(n);}
int T[2048],H[55][2048],countR,countP;
vector<int>cuts[4], cubic;
using map0=array<int,11>;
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
// Every projection record can have many lifts with identical nine-flat data.
struct Profile {
 int t[4], cost[65];
};
unordered_map<U,Profile> table;
int base[4][9];
void initbase(){
 assert(dim==10&&D0==296);
 for(int z=0;z<4;z++)for(int a=0;a<8;a++)for(int b=0;b<a;b++){
  int x=4<<a,y=4<<b;
  if(T[z]^T[z^x]^T[z^y]^T[z^x^y])base[z][a]|=1<<b,base[z][b]|=1<<a;
 }
 for(int x=0;x<N;x+=4)assert(!T[x]);
}
const Profile& profile(U key){
 auto [it,added]=table.try_emplace(key);
 auto &w=it->second;
 if(!added)return w;
 int p[9]={};
 for(int a=0;a<9;a++)for(int b=0;b<a;b++){
  int j=(a+2)*(a+1)/2+b+2;
  if(key>>j&1)p[a]|=1<<b,p[b]|=1<<a;
 }
 cut9::Data D;
 for(int t=0;t<4;t++){
  int q[9];for(int j=0;j<9;j++)q[j]=base[t][j]^p[j];
  w.t[t]=D.a[t]=cut9::hr(q);
  D.G[t]=cut9::gamma1(q);
 }
 cut9::book.build(D,w.cost);
 return w;
}
int passed;
constexpr U pure(){
 U z=0;
 for(int i=0;i<11;i++)for(int j=2;j<i;j++)z|=1ULL<<(i*(i-1)/2+j);
 return z;
}
// Walsh transform on the core. The two outputs at x are the sum and
// difference of the core transform at x and at x plus the coupling form.
template<int w> inline void fwht(short* r){
 for(int i=0;i<1024;i+=2*w)for(int j=i;j<i+w;j++){
  int a=r[j],b=r[j+w];r[j]=a+b;r[j+w]=a-b;
 }
 if constexpr(w<512)fwht<w*2>(r);
}
void test(int k,const vector<int>&v,U g){
 assert(k==0&&v.size()<=1);
 ++countR;kfreq[k][v.size()]++;
 alignas(64) short r[1024];
 for(int i=0;i<1024;i++)r[i]=T[i];
 for(U m=g;m;m&=m-1){
  auto h=H[first(m)];
  for(int x=0;x<1024;x++)r[x]^=h[x];
 }
 for(int i=0;i<1024;i++)r[i]=1-2*r[i];
 fwht<1>(r);
 int cnt[129]={};
 int l=v.empty()?0:v[0];
 for(int x=0;x<1024;x++){
  int p=abs(r[x]+r[x^l]),q=abs(r[x]-r[x^l]);
  assert(!(p%16||q%16));
  cnt[p/16]++;cnt[q/16]++;
 }
 int s=0,left=1172,t=128;
 while(left){
  int n=min(cnt[t],left);
  s+=t*n;left-=n;
  if(!left)break;
  --t;
 }
 if(s<8*(32+D0+36))return;
 countP++;nb[k][v.size()]++;
 // Bits 45 through 54 are the products with coordinate 10.
 const auto&w=profile((g^(U(l)<<45))&pure());
 bool pair=v.empty()&&cnt[4]==1024;
 // Keep the current cutoff t and update the top sum one entry at a time.
 int cum=0;
 for(int i=128;i>=t;i--)cum+=cnt[i];
 int j=0,A=999,B=0,C=0;
 for(int d=296;d<700;d+=2){
  int e=s/2-128-4*d;
  if(e<144)break;
  while(cum<=1024+d/2){assert(t>0);cum+=cnt[--t];}
  s+=t;
  while(j<=62&&w.cost[j]>e)j++;
  if(j>62)break;
  int b=(d-295)*4/3;
  if(b<2*j)continue;
  if(pair&&60*j+9*w.cost[j]>5608){
   bool ok=false;
   for(int z=j+1;z<=62&&2*z<=b;z++)if(w.cost[z]<=e&&60*z+9*w.cost[z]<=5608){ok=true;break;}
   if(!ok)continue;
  }
  A=min(A,2*j);B=max(B,b);C=max(C,e);
 }
 if(A>128)return;
 passed++;
 cout<<0<<' '<<g;
 if(l)cout<<' '<<l;
 cout<<":";
 for(int i=128;i>0;i--)if(cnt[i])cout<<' '<<i<<'.'<<cnt[i];
 cout<<": ";for(int x:w.t)cout<<x;
 cout<<' '<<A<<' '<<B<<' '<<C<<'\n';
}
U basis(vector<int>v){
 int p[11]={};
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
// Any selection of stabilizer elements suffices for coverage.
vector<map0> choose(vector<map0> const&S,int n=12){
 vector<map0> result;
 if(S.empty())return result;
 for(int i=0;i<n;i++){
  auto f=id;
  for(int t=0;t<17;t++)f=compose(f,S[gen()%S.size()]);
  result.push_back(f);
 }
 return result;
}
void orbit(int k,vector<int>v,unordered_set<U>&done){
 // First take orbits on coupling spaces, keeping stabilizer elements.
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
 // First project onto the quadratic monomials listed in the mask BLK.
 U piv[55]={};
 vector<int>order[2];
 int e[55],h[55];
 for(int r=0,i=0;i<dim;i++)for(int j=0;j<i;j++,r++){
   e[r]=i;h[r]=j;order[!(BLK>>r&1)].push_back(r);
 }
 auto red=[&](U a){
  for(auto& v:order)for(int j:v)if(a>>j&1)a^=piv[j];
  return a;
 };
 auto add=[&](U a){a=red(a);if(a)for(auto &v:order)for(int j:v)if(a>>j&1){piv[j]=a;return;}};
 for(int y:v)for(int j=1;j<N;j*=2)add(mono(y,j));
 for(int z=1;z<N;z*=2){
   U f=0;for(int m:cubic)if(m&z){int h=m^z;f^=mono(h&-h,h^(h&-h));}add(f);
 }
 vector<int>cols[2];int n[2];
 for(int r=0;r<2;r++){
  for(int j:order[r])if(!piv[j])cols[r].push_back(j);
  n[r]=cols[r].size();assert(n[r]<=27);
 }
 auto pack=[&](U a,int r){int w=0;for(int i=0;i<n[r];i++)w|=((a>>cols[r][i])&1)<<i;return w;};
 auto terms=[&](int m,int r){U a=0;for(int i=m;i;i&=i-1)a^=1ull<<cols[r][first(i)];return a;};
 auto image=[&](map0 p,U a){
  U z=0;for(;a;a&=a-1){int i=first(a);z^=mono(p[e[i]],p[h[i]]);}return red(z);
 };
 // Build a transformation on either projection or fiber by 9-bit chunks.
 auto make=[&](map0 p,int r,U src){
   lookup f{};
   for(int j=0;j<3;j++){
    auto z=f.g[j];
    for(int b=1;b<512;b<<=1){
     int c=j*9+first(b);int u=0;
     if(c<n[r])u=pack(image(p,1ull<<cols[r][c]),r);
     for(int a=0;a<b;a++)z[a+b]=z[a]^u;
    }
   }
   if(src){
    U a=image(p,src);assert(pack(a,0)==pack(src,0));
    for(int& x:f.g[0])x^=pack(a,1);
   }
   return f;
 };
 auto S=choose(sym,NSEL);vector<lookup> maps;
 for(auto p:S){
  for(int a:order[1])assert(pack(image(p,1ull<<a),0)==0);
  maps.push_back(make(p,0,0));
 }
 auto inverse=[&](map0 p){
  map0 w{};
  for(int t=1;t<N;t++)if(wt(act(p,t))==1)w[first(act(p,t))]=t;
  assert(compose(p,w)==id);return w;
 };
 vector<map0>IS;for(auto p:S)IS.push_back(inverse(p));
 vector<int> seen0(1<<n[0],-1);
 for(int m0=0;m0<seen0.size();m0++)if(seen0[m0]<0){
   // Traverse a projection orbit and obtain stabilizers of its representative.
   vector<int> qq={m0};seen0[m0]=0;
   vector<map0> to={id},back={id},fix;
   for(int t=0;t<qq.size();t++)for(int j=0;j<S.size();j++){
    int a=maps[j].apply(qq[t]);
    if(seen0[a]<0){
     seen0[a]=qq.size();qq.push_back(a);
     if(int(fix.size())<CAP){to.push_back(compose(S[j],to[t]));
     back.push_back(compose(back[t],IS[j]));}
    }else if(int(fix.size())<CAP){
     map0 p=compose(back[seen0[a]],compose(S[j],to[t]));if(p!=id)fix.push_back(p);
    }
   }
   U y=terms(m0,0);
   // On the remaining coefficients the stabilizer acts affinely.
   vector<lookup> fixed;
   for(auto p:choose(fix,8))fixed.push_back(make(p,1,y));
   vector<char> seen(1<<n[1]);int sat=0;
   for(int m=0;m<seen.size();m++){
    if(!seen[m]){
      test(k,v,y^terms(m,1));
      vector<int> qq={m};seen[m]=true;
      for(unsigned t=0;t<qq.size();t++)for(auto &f:fixed){
       int a=f.apply(qq[t]);
       if(!seen[a]){seen[a]=true;qq.push_back(a);}
      }
      sat+=qq.size();
    }
   }
   assert(sat==seen.size());
 }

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
 for(int i=0;i<11;i++)id[i]=1<<i;
 int n;cin>>D0>>BLK>>NSEL>>CAP>>dim>>n;N=1<<dim;
 assert(D0%2==0&&D0>=200&&D0<=698&&NSEL>0&&CAP>0);
 for(int i=dim;i<11;i++)id[i]=0;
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
  // Check there is an affine lift preserving the actual T.
  int signs=0;
  for(int x=0;x<N;x++)if(T[x]!=T[x^t])signs|=1<<par(x&r);
  assert(signs==1 || signs==2);
  assert(compose(p,p)==id);
  G.push_back(p);
 }
 // Explicit affine symmetries: images of the coordinate covectors and a translation.
 cin>>n;while(n--){
  map0 p=id;int s;for(int j=0;j<dim;j++)cin>>p[j];cin>>s;
  for(int x=0;x<N;x++){
   int y=s;for(int j=0;j<dim;j++)y^=par(p[j]&x)<<j;
   assert(T[x]==T[y]);
  }
  assert(compose(p,p)==id);
  if(find(G.begin(),G.end(),p)==G.end())G.push_back(p);
 }
 cin>>n;while(n--)for(int j=0;j<4;j++){
  int m;cin>>m;cuts[j].push_back(m);
 }
 initbase();
 for(int k=0;2*k<=11-dim;k++)for(int l=max(0,9-dim-2*k);l<=11-dim-2*k;l++){
  unordered_set<U>done;
  vector<int>v,w={0};go(k,l,v,w,done);
  U p=1,d=1;for(int i=0;i<l;i++)p*=N-(1<<i),d*=(1<<l)-(1<<i);assert(done.size()==p/d);
  cerr<<k<<' '<<l<<" count "<<kfreq[k][l]<<' '<<nb[k][l]<<endl;
 }
 cerr<<"all cases "<<countR<<' '<<countP<<' '<<passed<<endl;
}
