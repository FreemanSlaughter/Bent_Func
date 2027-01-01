// Biased T, affine nonconstant slope and weight 464. See tenaff.md.
#include<bits/stdc++.h>
using namespace std;
int wt(int x){return __builtin_popcount(x);}
int par(int x){return __builtin_parity(x);}
int lo(int x){return x&-x;}
int bit(int x){return __builtin_ctz(x);}
vector<int> pairs(int n){
 vector<int> p;
 for(int x=1;x<(1<<n);x++)if(wt(x)==2)p.push_back(x);
 return p;
}
using Perm=array<int,8>;
struct Blocks{
 int n; vector<int> mon;
 map<int,vector<Perm>> stab;
 Blocks(int n,bool extended):n(n),mon(pairs(n)){
  // The optional last bit completes an even subset.
  vector<Perm> gens;
  vector<int> p(n+extended);
  iota(p.begin(),p.end(),0);
  do{
   Perm g={};
   for(int i=0;i<n;i++)g[i]=((1<<p[i])^(extended?1<<p[n]:0))&((1<<n)-1);
   gens.push_back(g);
  }while(next_permutation(p.begin(),p.end()));
  vector<bool> seen(1<<mon.size());
  for(int r=0;r<(int)seen.size();r++)if(!seen[r]){
   int col[8]={};
   for(int s=r;s;s^=lo(s)){
    int m=mon[bit(s)];
    col[bit(m)]|=m^lo(m); col[bit(m^lo(m))]|=lo(m);
   }
   for(auto g:gens){
    int v[8]={};
    for(int i=0;i<n;i++)for(int y=g[i];y;y^=lo(y))v[i]^=col[bit(y)];
    int t=0;
    for(int i=0;i<(int)mon.size();i++){
      int m=mon[i]; t|=par(g[bit(m)]&v[bit(m^lo(m))])<<i;
    }
    seen[t]=true;
    if(t==r)stab[r].push_back(g);
   }
  }
 }
 int eval(int r,int x){
  int t=0;for(int s=r;s;s^=lo(s))t^=(x&mon[bit(s)])==mon[bit(s)];return t;
 }
};
int id,weight,nn,ni,bgt,cap;
using A=array<int,256>;
A tb[4],ta[4];
template<int N> void had(array<int,N>& x){
 for(int j=1;j<N;j*=2)for(int i=0;i<N;i+=2*j)
 for(int k=i;k<i+j;k++){int v=x[k],w=x[k+j];x[k]=v+w;x[k+j]=v-w;}
}
int profs,valid;
long long files[1025]={},counts[1025]={},surv[1025]={},total=0;
A h[4],g[4];
int best=1<<20;
using Wide=array<int,1024>;
int signum(int x){return (x>0)-(x<0);}
int ceiling(int n){return 136*n+63488-112*464-256;}
long long trials,late,fail,totalgood;
Wide TQ,active;
map<array<int,4>,int>summary;
// Recover a stronger comparison from bounds on the even channel itself.
int clip(array<int,512> v,const array<int,512>& signs){
 array<int,512>x,w=v,loss;
 had<512>(w);
 for(int i=0;i<512;i++) x[i]=abs(w[i])>16 ? signum(w[i]):0;
 had<512>(x);int ext=0;
 for(int i=0;i<512;i++){
  int bound=v[i]?(v[i]*x[i]>0?18:14):(signs[i]<0?12:16);
  loss[i]=abs(x[i])-bound;ext=max(ext,loss[i]);
 }
 int best=0;
 for(int d=1;d<=ext;d++){
  if(find(loss.begin(),loss.end(),d)==loss.end())continue;
  int sum=0;array<int,512> t{};
  for(int i=0;i<512;i++)if(loss[i]>=d)t[i]=signum(x[i]),sum+=loss[i];
  had<512>(t);
  int add=1<<30;
  for(int i=0;i<512;i++)if(t[i]){
   int a=abs(abs(w[i])-16)*8*sum;
   add=min(add,(a+abs(t[i])-1)/abs(t[i]));
  }
  best=max(best,add);
 }
 return best;
}
bool odd(const Wide& L,const Wide& active,const Wide& signs,int room){
 array<int,512> v{},mask{};int k=0;
 for(int i=0;i<1024;i++)if(L[i]){
  mask[k]=!active[i]; // active here is T+L
  v[k]=mask[k]?2+16*signs[i]:-14;k++;
 }
 assert(k==512);
 auto W=v;had<512>(W);
 for(int cutoff=512;cutoff<=2048;cutoff+=64){
  array<int,512> coef{};int sum=0;
  for(int j=1;j<512;j++)if(abs(W[j])>cutoff){
   coef[j]=signum(W[j]);sum+=abs(W[j])-512;
  }
  if(!sum)break;
  had<512>(coef);
  for(int c=0;c<=32;c++){
   int rhs=sum+c*(W[0]-512),den=0;
   for(int j=0;j<512;j++){
    int t=c+coef[j];
    if(!mask[j])rhs+=28*min(0,t);
    else den=max(den,signum(v[j])*t);
   }
   if(8*rhs>room*den)return true;
  }
 }
 return false;
}

void affcheck(int h,const Wide& W,const Wide&r){
 int nprime=nn;
 for(int b=1;b<1024;b++)for(int m:{0,1}){
  int p=(nprime+(m?-TQ[b]:TQ[b]))/2;
  int n=512-nprime+2*p;
  assert(n==496||n==528);
  int base=112*(512+p-n)+224*h;
  if(base+80*p>ceiling(n))continue;
  trials++;
  int cost=base+144*p;
  int delta=0;
  for(int i=0;i<1024;i++)delta+=max(0,abs(W[i]+(m?-W[i^b]:W[i^b]))-32);
  cost-=2*delta;
  if(cost>ceiling(n))continue;
  late++;
  Wide L;
  for(int i=0;i<1024;i++)L[i]=m^par(i&b);
  int room=ceiling(n)-cost;
  if(h==66){
    int asgn=0;
    for(int i=0;i<1024;i++){
     int p=r[i]*(1-2*(1^(wt(i)%4==3)^(wt(i)/4%2)));
     if(!active[i])assert(p==1);
     else {assert(!asgn||asgn==p);asgn=p;}
    }
    continue;
  }
  if(h==110||h==114){
   array<int,512> y{},s{};int j=0;
   for(int i=0;i<1024;i++)if(!L[i]){s[j]=r[i];y[j++]=r[i]*active[i];}
   room-=clip(y,s);
   if(room<0)continue;
  }

  if(!odd(L,active,r,room)){
    if(fail<10)cout<<" residual "<<n<<" "<<p<<" "<<h<<" "<<room<<endl;
    fail++; summary[{n,p,h,room}]++;
  }
 }
}
void check(int u,int v,int w){
 int a=h[0][u],b=h[1][v],c=h[2][w],d=h[3][u^v^w];
 int idx[4]={u,v,w,u^v^w};
 // Four independent signs, modulo simultaneous negation.
 for(int k=0;k<8;k++){
  int corr=abs(a+(k&1?-b:b)+(k&2?-c:c)+(k&4?-d:d));
  if(corr<cap)continue;
  int l=(ni-corr)/2;counts[l]++;total++;
  int sg=(a+(k&1?-b:b)+(k&2?-c:c)+(k&4?-d:d)<0?-1:1);
  Wide W,r;
  for(int j=0;j<4;j++){
    A cmp=h[j],cmp2=g[j];had<256>(cmp);had<256>(cmp2);
    for(int i=0;i<256;i++){
      int sign=sg*(1-2*par(i&idx[j]))*(j&&((k>>(j-1))&1)?-1:1);
      r[j*256+i]=(cmp[i]+cmp2[i])/256*sign;
      W[j*256+i]=cmp2[i]/256*sign;
    }
  }
  if(nn==496&&l<110){
    assert(l==66);
    int asgn=0;
    for(int i=0;i<1024;i++){
      int p=r[i]*(1-2*(1^(wt(i)%4==3)^(wt(i)/4%2)));
      if(!active[i])assert(p==1);
      else {assert(!asgn||asgn==p);asgn=p;}
    }
  }
  had<1024>(W);
  affcheck(l,W,r);
 }
}
void inspect(A& f){
 profs++;
 int bound=0;
 for(int j=0;j<4;j++){
  for(int x=0;x<256;x++)h[j][x]=f[x]*tb[j][x];
  had<256>(h[j]);int t=0;for(int y:h[j])t=max(t,abs(y));bound+=t;
 }
 if(bound<cap)return;
 valid++;
 for(int j=0;j<4;j++){
  for(int x=0;x<256;x++)g[j][x]=f[x]*ta[j][x];
  had<256>(g[j]);
 }
 int peaks[4]={};
 vector<int> list[4];
 for(int j=0;j<4;j++){
   for(int t:h[j])peaks[j]=max(peaks[j],abs(t));
   for(int u=0;u<256;u++)if(abs(h[j][u])+bound-peaks[j]>=cap)list[j].push_back(u);
   sort(list[j].begin(),list[j].end(),[j](int u,int v){return abs(h[j][u])>abs(h[j][v]);});
 }
 for(int u:list[0]){
  int ub=bound-peaks[0]-peaks[1]+abs(h[0][u]);
  for(int v:list[1]){
   int vb=ub+abs(h[1][v]);if(vb<cap)break;
   int wb=vb-peaks[2];
   for(int w:list[2]){
    int e=wb+abs(h[2][w]); if(e<cap)break;
    if(e-peaks[3]+abs(h[3][u^v^w])>=cap)check(u,v,w);
   }
  }
 }
}
void walk(Blocks& a, Blocks& b){
 int n=a.n,m=b.n;
 for(auto& [p,U]:a.stab)for(auto& [q,V]:b.stab){
  if(n==m&&q<p)continue; // The two size-five blocks are interchangeable.
  A base;
  for(int x=0;x<256;x++)base[x]=1-2*(a.eval(p,x)^b.eval(q,x>>n));
  // Orbit representatives for the cross terms under the two stabilizers.
  vector<bool> seen(1<<(n*m));
  for(int h=0;h<(int)seen.size();h++)if(!seen[h]){
   for(auto& gu:U){
    int y[8]={};
    for(int i=0;i<n;i++)for(int s=gu[i];s;s^=lo(s))y[i]^=(h>>(m*bit(s)))&((1<<m)-1);
    for(auto& v:V){
     int pp=0;
     for(int i=0;i<n;i++)for(int j=0;j<m;j++)pp|=par(y[i]&v[j])<<(i*m+j);
     seen[pp]=true;
    }
   }
   int z[64]={};
   for(int x=1;x<(1<<n);x++)z[x]=z[x^lo(x)]^((h>>(m*bit(x)))&((1<<m)-1));
   A f;
   for(int x=0;x<256;x++)f[x]=base[x]*(1-2*par(z[x&((1<<n)-1)]&(x>>n)));
   inspect(f);
  }
 }
}
int main(){
 for(weight=464;weight<=464;weight+=(weight==464?56:8)){
 id=weight==528;int n=id?4:6,m=8-n;Blocks a(n,weight>464),b(m,weight>464);
 for(int flip=0;flip<2;flip++){
 nn=profs=valid=0;total=0;best=1<<20;
 fill(files,files+1025,0);fill(counts,counts+1025,0);fill(surv,surv+1025,0);
 int bsum=0;
 for(int x=0;x<1024;x++){
  int c=(wt(x&((1<<n)-1))+1)/2+(wt((x&255)>>n)+1)/2+(id?0:-2)+(wt(x>>8)>0)*(id?-1:1);
  int B=(c+5)%4<2,T=(c+4)%2;
  if(weight==464){int k=wt(x);B=1^(k%4==3)^(k/4%2);T=k/2%2;}
  T^=flip;
  active[x]=T;bsum+=B;nn+=T;
  tb[x>>8][x&255]=(1-T)*(1-2*B);
  ta[x>>8][x&255]=(T)*(1-2*B);
 }
 ni=1024-nn;assert(nn==496||nn==528);assert(2*bsum==weight);
 bgt=136*nn+63488-112*weight-256;
 cap=ni-2*(nn==496?159:145);TQ=active;had<1024>(TQ);trials=late=fail=0;summary.clear();
 walk(a,b);assert(fail==0);
 cout<<"T+L weight "<<nn<<" tested "<<total<<" hyperplanes "<<trials<<" before final refinements "<<late<<" unresolved "<<fail<<endl;
 for(auto&[k,v]:summary)cout<<k[0]<<" "<<k[1]<<" "<<k[2]<<" "<<k[3]<<" "<<v<<endl;
 }
 }
}
