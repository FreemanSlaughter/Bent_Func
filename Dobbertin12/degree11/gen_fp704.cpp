// Eleven-dimensional homogeneous cubic phases. See fp704.md.
// Input: a row from cubictop704.cpp compiled with -DGENERATORS.
// Output: one quadratic mask per entry in the phase cover, in increasing
// numerical order of the bitmasks for the two-element coordinate subsets.
#include<bits/stdc++.h>
#include<immintrin.h>
#ifdef NDEBUG
#error "Run the coverage checks with assertions enabled."
#endif
using namespace std;
using U=uint64_t;
// The last coordinate homogenizes affine maps on the 44-bit quotient.
using M=array<U,45>;
bool quick=false,large=false,dynamicFlag=false;
U bit(int j){return 1ull<<j;}
int low(U a){return __builtin_ctzll(a);}
U act(const M&a,U t){
 U z=0;for(;t;t&=t-1)z^=a[low(t)];return z;
}
M id,canonical;
vector<M> transforms;
vector<int> terms;
struct Basis{
 U row[55]={},code[55]={};
 vector<U> v;
 U coords(U x){
   U a=0;while(x){int i=low(x);assert(row[i]); x^=row[i];a^=code[i];}
   return a;
 }
 bool add(U x){
   U y=x,a=bit(v.size());while(y){int i=low(y);if(!row[i]){
      row[i]=y;code[i]=a;v.push_back(x);return true;
   }y^=row[i];a^=code[i];}return false;
 }
};
vector<int> seq;
void prepare(){
 int n,d,u;cin>>d>>n;assert(cin&&d==11&&n>=1&&n<=165);
 vector<int> A;
 while(n--){cin>>u;A.push_back(u);assert(cin&&u>=0&&u<2048&&__builtin_popcount(u)==3);}
 int pos[2048]={};
 for(int i=0;i<2048;i++)if(__builtin_popcount(i)==2){
    pos[i]=terms.size();terms.push_back(i);
 }
 auto pair=[&](int m){assert(__builtin_popcount(m)==2);return bit(pos[m]);};
 // First quotient the quadratics by the eleven independent contractions.
 Basis B;
 for(int x=1;x<2048;x*=2){
   U y=0;for(int m:A)if(m&x)y^=pair(m^x);assert(B.add(y));
 }
 for(int i=0;i<55;i++)B.add(bit(i));
 assert(B.v.size()==55);
 cin>>n;assert(cin&&n>=0);
 while(n--){
    int rows[11];for(auto&x:rows){cin>>x;assert(cin&&x>0&&x<2048);}
    bool p[2048]={};
    auto sub=[&](int m){
       int t=1;int mon[2048]={};
       for(;m;m&=m-1){
         int r=rows[low(m)],z[2048]={},s=0;
         for(int j=0;j<t;j++)for(int a=r;a;a&=a-1)z[mon[j]|(a&-a)]^=1;
         for(int j=0;j<2048;j++)if(z[j]){assert(s<2048);mon[s++]=j;}
         t=s;
       }
       U q=0;
       for(int j=0;j<t;j++){
           int a=mon[j];if(__builtin_popcount(a)==3)p[a]=!p[a];
           else if(__builtin_popcount(a)==2)q^=pair(a);
       }return B.coords(q)>>11;
    };
    Basis tmp;for(int a:rows)assert(tmp.add(a));
    U q=0;for(int a:A){q^=sub(a);p[a]=!p[a];}
    for(bool a:p)assert(!a);
    M f={};f[44]=q|bit(44);
    for(int i=0;i<44;i++)f[i]=sub(terms[low(B.v[11+i])]);
    transforms.push_back(f);
 }
 for(int i=0;i<45;i++)id[i]=bit(i);
 // Build invariant subspaces in the quotient by adjoining the orbit
 // of a basis element with smallest increase in dimension.
 Basis C;
 while(C.v.size()<44){
    Basis best;
    for(int i=0;i<44;i++){
        Basis h=C;if(!h.add(bit(i)))continue;
        for(size_t j=C.v.size();j<h.v.size();j++)for(auto&f:transforms)h.add(act(f,h.v[j]));
        if(best.v.empty()||h.v.size()<best.v.size())best=h;
    }
    C=best;
    seq.push_back(44-C.v.size());
 }
 // Reverse the basis order so invariant tails give invariant projections.
 reverse(C.v.begin(),C.v.end());
 auto enc=[&](U a){
    U y=C.coords(a&(bit(44)-1)),z=a&bit(44);
    for(;y;y&=y-1)z|=bit(43-low(y));
    return z;
 };
 for(int i=0;i<44;i++)for(U z=C.v[i];z;z&=z-1)canonical[i]^=B.v[11+low(z)];
 for(M&f:transforms){
   M g={};for(int i=0;i<44;i++)g[i]=enc(act(f,C.v[i]));g[44]=enc(f[44]);
   for(int x:seq)for(int i=x;i<44;i++)assert(!(g[i]&(bit(x)-1)));
   f=g;
 }
 for(int x:seq)cerr<<x<<' ';
 cerr<<'\n';
}
M compose(const M&a,const M&b,int k){
 M f={};for(int i=k;i<=44;i++)f[i]=act(a,b[i]);return f;
}
M inverse(const M&f,int k){
 U a[45]={},b[45]={};
 for(int i=k;i<=44;i++){
   U x=f[i],y=bit(i);
   while(x){
    int j=low(x);if(!a[j]){a[j]=x;b[j]=y;break;}
    x^=a[j];y^=b[j];
   }
   assert(x);
 }
 M g={};
 for(int i=44;i>=k;i--){
    U x=a[i]^bit(i),y=b[i];g[i]=y^act(g,x);
 }
 return g;
}
// Products of any subgroup generators are valid. Fewer generators can
// increase the number of emitted masks, but cannot omit a phase.
mt19937 rng(7911);
int trim(vector<M>&s,int k){
 for(auto&f:s)for(int i=0;i<k;i++)f[i]=0;
 sort(s.begin(),s.end());s.erase(unique(s.begin(),s.end()),s.end());
 M zero=id; for(int i=0;i<k;i++)zero[i]=0;
 s.erase(remove(s.begin(),s.end(),zero),s.end());
 if(s.size()<=(quick?10:16))return s.size();
 vector<M> t;
 for(int i=0;i<(quick?10:16);i++){
    M a=zero;
    for(int j=0;j<(quick?12:9);j++)a=compose(a,s[rng()%s.size()],k);
    t.push_back(a);
 }
 s.swap(t);return s.size();
}
struct Lut {
   int b[3][256];
   int apply(int x)const{return b[0][x&255]^b[1][(x>>8)&255]^b[2][(x>>16)&255];}
   void build(const M&f,int k,int h){
      int z=bit(h-k)-1;
      for(int a=0;a<3;a++){
         b[a][0]=a?0:((f[44]>>k)&z);
         for(int i=1;i<256;i++){
            int j=k+8*a+low(i);
            b[a][i]=b[a][i&(i-1)]^(j<h?((f[j]>>k)&z):0);
         }
      }
   }
};
U countR=0,countAll=0;
bool quiet=false;
void emit(U x,U size){
   if(!quiet)cout<<act(canonical,x)<<'\n';
   countR++;countAll+=size;
}
void cover(vector<M> s,int k,U offset,U mass,bool nested=false){
 // Recompute a finer flag on the remaining 24 coordinates under the
 // current stabilizer. The retained prefix and its lifting are unchanged.
 if(dynamicFlag&&k==20&&!nested){
    auto oldSeq=seq;auto oldCan=canonical;
    Basis C;
    seq.clear();
    while(C.v.size()<24){
       Basis best;
       for(int i=20;i<44;i++){
           Basis h=C;if(!h.add(bit(i)))continue;
           for(size_t j=C.v.size();j<h.v.size();j++)for(auto&f:s)h.add(act(f,h.v[j]));
           if(best.v.empty()||h.v.size()<best.v.size())best=h;
       }
       C=best;
       seq.push_back(44-C.v.size());
    }
    reverse(C.v.begin(),C.v.end());
    auto encode=[&](U a){
       U y=C.coords(a&(bit(44)-1)),z=a&bit(44);
       for(;y;y&=y-1)z|=bit(43-low(y));
       return z;
    };
    for(int i=20;i<44;i++)canonical[i]=act(oldCan,C.v[i-20]);
    for(M&f:s){
       M g={};for(int i=20;i<44;i++)g[i]=encode(act(f,C.v[i-20]));
       g[44]=encode(f[44]);
       for(int x:seq)for(int i=x;i<44;i++)assert(!(g[i]&(bit(x)-1)));
       f=g;
    }
    cover(move(s),k,offset,mass,true);
    seq=oldSeq;canonical=oldCan;
    return;
 }

 // The span of pure translations, closed under the linear parts, acts
 // inside each orbit. When the quotient is short, traverse it directly.
 if(large&&k>=17){
    Basis F;
    for(auto&f:s){
       bool tr=true;for(int i=k;i<44;i++)if(f[i]!=bit(i)){tr=false;break;}
       if(tr)F.add(f[44]^bit(44));
    }
    for(int i=0;i<int(F.v.size());i++)for(auto&f:s)F.add(act(f,F.v[i]));
    U mask=0;
    for(int a=k;a<44;a++)if(!F.row[a])mask|=bit(a);
    int d=__builtin_popcountll(mask);
    if(d<=13){
       auto reduce=[&](U x){
          for(int a=k;a<44;a++)if(x&bit(a))x^=F.row[a];
          return int(_pext_u64(x,mask));
       };
       vector<array<int,14>> data;
       for(auto&f:s){
          array<int,14> a{};int j=0;bool id=true;
          for(U t=mask;t;t&=t-1){
             a[j]=reduce(f[low(t)]);
             id&=(a[j]==(1<<j));
             j++;
          }
          a[13]=reduce(f[44]);if(!id||a[13])data.push_back(a);
       }
       sort(data.begin(),data.end());data.erase(unique(data.begin(),data.end()),data.end());
       vector<Lut> end;
       for(auto&a:data){
          M t{};for(int j=0;j<d;j++)t[j]=a[j];t[44]=a[13];
          end.emplace_back();end.back().build(t,0,d);
       }
       vector<unsigned char> done(1<<d);
       vector<int> q;
       for(int i=0;i<(1<<d);i++)if(!done[i]){
          q.clear();q.push_back(i);done[i]=1;
          for(int j=0;j<int(q.size());j++){
             int x=q[j];for(auto&l:end){
                int y=l.apply(x);if(!done[y]){done[y]=1;q.push_back(y);}
             }
          }
          emit(offset|_pdep_u64(i,mask),(mass<<F.v.size())*q.size());
       }
       return;
    }
 }
 int n=trim(s,k);
 int h=44;
 if(44-k>(large?13:15)){
    for(int i:seq)if(i>k)h=i;
    for(int i:seq)if(i>k&&i-k<=10){h=i;break;}
 }
 assert(h>k && h-k<=24);
 int size=1<<(h-k);
 vector<Lut> lut(n);
 for(int i=0;i<n;i++)lut[i].build(s[i],k,h);
 if(h==44){
    vector<unsigned char> done(size);
    vector<int> q;
    for(int m=0;m<size;m++)if(!done[m]){
       q.clear();q.push_back(m);done[m]=1;
       for(unsigned i=0;i<q.size();i++){
          int v=q[i];for(auto&l:lut){
            int y=l.apply(v);if(!done[y]){done[y]=1;q.push_back(y);}
          }
       }
       emit(offset|(U(m)<<k),mass*q.size());
    }
    return;
 }
 vector<M> inv(n);
 for(int i=0;i<n;i++){
    inv[i]=inverse(s[i],k);
    M g=compose(s[i],inv[i],k);
    for(int j=k;j<=44;j++)assert(g[j]==bit(j));
 }
 // Record a tree from each prefix representative to its projected orbit.
 vector<int> parent(size,-1),q;
 vector<signed char> op(size);
 for(int m=0;m<size;m++)if(parent[m]<0){
     q.clear();q.push_back(m);parent[m]=m;
     vector<pair<int,int>> edges;
     int cnt=0;
     for(unsigned i=0;i<q.size();i++){
       int x=q[i];for(int j=0;j<n;j++){
          int y=lut[j].apply(x);
          if(parent[y]<0){q.push_back(y);parent[y]=x;op[y]=j;}
          else{
             if(cnt<(quick?26:54))edges.emplace_back(x,j);
             else {unsigned pos=rng()%(cnt+1);if(pos<(quick?26:54))edges[pos]={x,j};}
             cnt++;
          }
       }
     }
     // Edges off a tree give maps from the representative back to itself.
     // Restrict these maps to its fibre by incorporating the fixed prefix.
     vector<M> stab;
     for(auto [x,j]:edges){
         int y=lut[j].apply(x);
         M a=s[j];
         while(x!=m){a=compose(a,s[op[x]],k);x=parent[x];}
         while(y!=m){a=compose(inv[op[y]],a,k);y=parent[y];}
         U z=U(m)<<k;
         a[44]^=act(a,z)^z;
         assert(!(a[44]&(bit(h)-1)));
         stab.push_back(a);
     }
     cover(move(stab),h,offset|(U(m)<<k),mass*q.size(),nested);
 }
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 for(int i=1;i<argc;i++){
    string arg=argv[i];
    if(arg=="--quick")quick=true;
    else if(arg=="--large")large=true;
    else if(arg=="--dynamic")large=dynamicFlag=true;
    else if(arg=="--count")quiet=true;
    else return 2;
 }
 assert(!quick||!large);
 prepare();
 cover(move(transforms),0,0,1);
 assert(countAll==bit(44));
 cerr<<"all cases "<<countR<<endl;
 return 0;
}
