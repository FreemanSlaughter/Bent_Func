// Phase cover at weight 656 for the classes with a zero nine-flat.
// See small656lo.md. Adapted from nine640high_gen.cpp and small640gen.cpp:
// the projection block and the preliminary defect are read from the input.
// Adapts check_phase608.cpp with orbit enumeration on two blocks.
#include<bits/stdc++.h>
using namespace std;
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
// Full phase transform and the list of section half-ranks.
void test(int k,const vector<int>&v,U g){
 ++countR;kfreq[k][v.size()]++;
 int r[2048];
 int H0[2048];memcpy(H0,T,N*sizeof(int));for(U m=g;m;m&=m-1){int t=first(m);for(int i=0;i<N;i++)H0[i]^=H[t][i];} for(int x=0;x<N;x++){
  int q=H0[x];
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
 int c[129]={},a=0,left=1024+D0/2;
 for(int h:r){assert(h%16==0);c[abs(h)/16]++;}
 for(int i=128;i;i--){int b=min(c[i],left);a+=b*i;left-=b;}
 if(a<8*(32+D0+36))return;
 countP++;nb[k][v.size()]++;
 cout<<k<<' '<<g;
 for(int h:v)cout<<' '<<h;
 cout<<":";
 for(int i=128;i;i--)if(c[i])cout<<' '<<i<<'.'<<c[i];
 cout<<":";
 for(int h=0;h<int(cuts[0].size());h++){
  int i=cuts[0][h],j=cuts[1][h],A=1-2*cuts[2][h],B=1-2*cuts[3][h],done=0,u[4]={-1,-1,-1,-1};
  for(int x=0;x<2048&&done<4;x++){
   int t=r[x],s=A*r[x^i],p=B*r[x^j],q=A*B*r[x^i^j],f[4]={t+s+p+q,t-s+p-q,t+s-p-q,t-s-p+q};
   for(int z=0;z<4;z++)if(u[z]<0&&f[z]){assert(wt(abs(f[z]))==1);u[z]=11-first(abs(f[z]));done++;}
  }
  assert(done==4);cout<<' ';for(int val:u)cout<<val;
 }
 cout<<'\n';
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
    for(int b=1;b<512;b++){
     int c=j*9+first(b);int u=0;
     if(c<n[r])u=pack(image(p,1ull<<cols[r][c]),r);
     z[b]=z[b&(b-1)]^u;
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
  if(find(G.begin(),G.end(),p)==G.end())G.push_back(p);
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
