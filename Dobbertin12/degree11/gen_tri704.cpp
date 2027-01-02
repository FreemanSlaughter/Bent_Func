// Extends the two-block cover from gen_tri688.cpp to selected eleven-variable
// models at 704. The extra entry of a map encodes the quadratic offset uL
// of the affine action on phase corrections. Work modulo affine terms.
#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;int dim,N;
int first(U n){return __builtin_ctzll(n);}
int wt(int n){return __builtin_popcount(n);}
int flag=0;long long countR=0;
vector<int> cubic;
using map0=array<int,12>;
map0 id;
int act(map0 const&A,int m){int y=0;for(;m;m&=m-1)y^=A[first(m)];return y;}
map0 compose(map0 const&A,map0 const&B){
 map0 r={};for(int i=0;i<dim;i++)r[i]=act(A,B[i]);r[11]=(A[11]^act(A,B[11]))&~64;return r;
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
void orbit(bool extra){
 // Use a subgroup of the checked symmetries. No free bits here.
 vector<map0> sym;
 for(auto &p:G) if(sym.size()<512 && p!=id) sym.push_back(p);
 // Select the quotient given by the model-specific flag.
 U piv[55]={};
 vector<int>order[2];
 int e[55],h[55];
 for(int r=0,i=0;i<dim;i++)for(int j=0;j<i;j++,r++){
   e[r]=i;h[r]=j;bool proj=!(flag>>i&1)&&!(flag>>j&1);order[!proj].push_back(r);
 }
 auto red=[&](U a){
  for(auto& v:order)for(int j:v)if(a>>j&1)a^=piv[j];
  return a;
 };
 auto add=[&](U a){a=red(a);if(a)for(auto &v:order)for(int j:v)if(a>>j&1){piv[j]=a;return;}};
 for(int z=1;z<N;z*=2){
   U f=0;for(int m:cubic)if(m&z){int h=m^z;f^=mono(h&-h,h^(h&-h));}add(f);
 }
 vector<int>cols[2];int n[2];
 for(int r=0;r<2;r++){
  for(int j:order[r])if(!piv[j])cols[r].push_back(j);
  n[r]=cols[r].size();assert(n[r]<=27);
 }
 cerr<<"blocks "<<n[0]<<" "<<n[1]<<endl;auto pack=[&](U a,int r){int w=0;for(int i=0;i<n[r];i++)w|=((a>>cols[r][i])&1)<<i;return w;};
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
     if(!(b&(b-1)))u=(c<n[r]?pack(image(p,1ull<<cols[r][c]),r):0);else u=z[b&-b];
     z[b]=z[b&(b-1)]^u;
    }
   }
   if(r){
    U a=image(p,src)^red(mono(64,p[11]));assert(pack(a,0)==pack(src,0));
    for(int& x:f.g[0])x^=pack(a,1);
   }
   return f;
 };
 auto S=choose(sym);
 if(extra){
  // An arbitrary subgroup covers all phases, but extra shears can reduce
  // the number of representatives considerably.
  vector<map0> shears;
  for(auto p:G){
    bool ok=true;
    for(int i=0;i<6;i++)if((p[i]&63)!=id[i])ok=false;
    if(ok)shears.push_back(p);
  }
  for(auto p:choose(shears,8))S.push_back(p);
 }
 vector<lookup> maps;
 for(auto p:S){
  assert(pack(red(mono(64,p[11])),0)==0);
  for(int a:order[1])assert(pack(image(p,1ull<<a),0)==0);
  maps.push_back(make(p,0,0));
 }
 auto inverse=[&](map0 p){
  map0 w{};
  for(int t=1;t<N;t++)if(wt(act(p,t))==1)w[first(act(p,t))]=t;
  w[11]=act(w,p[11])&~64;assert(compose(p,w)==id);return w;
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
     to.push_back(compose(S[j],to[t]));
     back.push_back(compose(back[t],IS[j]));
    }else if(fix.size()<512){
     map0 p=compose(back[seen0[a]],compose(S[j],to[t]));if(p!=id)fix.push_back(p);
    }
   }
   U y=terms(m0,0);
   // On the remaining coefficients the stabilizer acts affinely.
   vector<lookup> fixed;
   for(auto p:choose(fix,8))fixed.push_back(make(p,1,y));
   // A stabilizer element acting as a pure translation on this fibre
   // can be eliminated, as can every conjugate of such a translation.
   int row[28]={};vector<int> trans;
   auto reduce=[&](int a){
    for(int j=0;j<(int)trans.size();j++){
     int v=trans[j];if(a&(v&-v))a^=v;
    }
    return a;
   };
   auto insert=[&](int a){
    a=reduce(a);if(a){trans.push_back(a);row[first(a)]=a;}
   };
   for(auto &p:fix){
     bool tr=true;
     for(int j:cols[1])if(image(p,1ull<<j)!=(1ull<<j)){tr=false;break;}
     if(tr)insert(pack(image(p,y)^red(mono(64,p[11]))^y,1));
   }
   for(int j=0;j<(int)trans.size();j++)for(auto&f:fixed)insert(f.apply(trans[j])^f.apply(0));
   vector<int> free;
   for(int j=0;j<n[1];j++)if(!row[j])free.push_back(j);
   int nn=free.size();
   auto unpack=[&](int a){int b=0;for(;a;a&=a-1)b|=1<<free[first(a)];return b;};
   auto project=[&](int a){a=reduce(a);int b=0;for(int j=0;j<nn;j++)b|=((a>>free[j])&1)<<j;return b;};
   for(auto&f:fixed){
    lookup z{}; int t=f.apply(0);
    for(int j=0;j<3;j++)for(int b=1;b<512;b++){
     int k=9*j+first(b);
     int w=0;
     if(!(b&(b-1)))w=(k<nn?project(f.apply(1<<free[k])^t):0);else w=z.g[j][b&-b];
     z.g[j][b]=z.g[j][b&(b-1)]^w;
    }
    for(auto &u:z.g[0])u^=project(t);
    f=z;
   }
   vector<char> seen(1<<nn);int sat=0;
   vector<int> qq2;
   for(int m=0;m<seen.size();m++){
    if(!seen[m]){
      cout<<(y^terms(unpack(m),1))<<'\n';
      ++countR;
      qq2.clear();qq2.push_back(m);seen[m]=true;
      for(unsigned t=0;t<qq2.size();t++)for(auto &f:fixed){
       int a=f.apply(qq2[t]);
       if(!seen[a]){seen[a]=true;qq2.push_back(a);}
      }
      sat+=qq2.size();
    }
   }
   assert(sat==seen.size());

 }

}
int main(int argc,char** argv){
 assert(argc==2||(argc==3&&string(argv[2])=="--shears"));
 flag=atoi(argv[1]);assert(flag&64);
 ios_base::sync_with_stdio(false);cin.tie(nullptr);
 for(int i=0;i<11;i++)id[i]=1<<i;
 int n;cin>>dim>>n;assert(dim==11);N=1<<dim;
 for(int i=0;i<n;i++){
  int m;cin>>m;if(wt(m)==3)cubic.push_back(m);
 }
 cin>>n;while(n--){
  map0 p=id;
  for(int j=0;j<dim;j++)cin>>p[j];
  cin>>p[11];G.push_back(p);
 }
 cin>>n;assert(cin && n==0);
 orbit(argc==3);
 cerr<<"all cases "<<countR<<endl;
}
