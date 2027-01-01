// Exact comparison on eight-bit sections. See tenzero.md.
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
void check(int u,int v,int w){
 int a=h[0][u],b=h[1][v],c=h[2][w],d=h[3][u^v^w];
 int idx[4]={u,v,w,u^v^w};
 // Four independent signs, modulo simultaneous negation.
 for(int k=0;k<8;k++){
  int corr=abs(a+(k&1?-b:b)+(k&2?-c:c)+(k&4?-d:d));
  if(corr<cap)continue;
  int l=(ni-corr)/2;counts[l]++;total++;
  int cost=144*nn+224*l;
  int gap=10000;
  array<int,1024> x;
  for(int i=0;i<256;i++){
   int p=g[0][u^i], q=g[1][v^i]*(k&1?-1:1),r=g[2][w^i]*(k&2?-1:1),s=g[3][i^u^v^w]*(k&4?-1:1);
   int t=0;
   for(int j:{p+q+r+s,p-q+r-s,p+q-r-s,p-q-r+s}){
    assert((abs(j)%8)==4);
    cost-=4*max(0,abs(j)-16);
    gap=min(gap,abs(abs(j)-16));
    x[i+256*t++]=(abs(j)>16?((j>0)?1:-1):0);
   }
  }
  if(cost<=bgt){
   assert(gap==4||gap==12); files[l]++;
   // Peaks of the unconstrained optimal coefficient pattern.
   had<1024>(x);
   int ext=0;for(int y:x)ext=max(ext,abs(y));
   int npeak=0,rk=0,z=-1,piv[10]={};
   for(int i=0;i<1024;i++)if(abs(x[i])==ext){
    if(z<0)z=i;
    npeak++;
    for(int v=i^z;v;){
     int l=bit(v);
     if(piv[l])v^=piv[l];else{piv[l]=v;rk++;break;}
    }
   }
   int need=max(0,ext-36);
   if(npeak>2&&need>(1024>>rk)){
     int u=1024>>rk;
     need=u+(npeak*(need-u)+npeak-3)/(npeak-2);
   }
   cost+=4*gap*need;

   if(cost<=bgt){
    surv[l]++;
    assert(weight==464&&nn==496&&l==66);
    int activeSign=0;for(int j=0;j<4;j++){
     A cmp=h[j],cmp2=g[j];had<256>(cmp);had<256>(cmp2);
     for(int i=0;i<256;i++){
       int sign=(a+(k&1?-b:b)+(k&2?-c:c)+(k&4?-d:d)<0?-256:256)*(1-2*par(i&idx[j]))*(j&&((k>>(j-1))&1)?-1:1);
       assert(cmp[i]==sign*tb[j][i]);
       if(cmp2[i]){assert(abs(cmp2[i])==256&&ta[j][i]);int e=cmp2[i]==sign*ta[j][i]?1:-1;assert(!activeSign||activeSign==e);activeSign=e;}
     }
    }
   }
  }
  best=min(best,cost);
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
 for(weight=464;weight<=528;weight+=(weight==464?56:8)){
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
  bsum+=B;nn+=T;
  tb[x>>8][x&255]=(1-T)*(1-2*B);
  ta[x>>8][x&255]=(T)*(1-2*B);
 }
 ni=1024-nn;assert(nn==496||nn==528);assert(2*bsum==weight);
 bgt=136*nn+63488-112*weight-256;
 cap=ni-2*((bgt-80*nn-1024)/224);
 walk(a,b);
 int minimum=0;while(minimum<=1024&&!counts[minimum])minimum++;
 assert(minimum==(weight==464?(nn==496?66:110):weight==520?(nn==496?86:90):(nn==496?90:86)));
 int precount=accumulate(files,files+1025,0LL),postcount=accumulate(surv,surv+1025,0LL);
 cout<<"weight "<<weight<<" active "<<nn<<" inactive minimum "<<minimum<<" polars "<<profs<<" passed "<<valid<<" tested "<<total
     <<" before clipping "<<precount<<" after "<<postcount<<" best "<<best<<" ceiling "<<bgt<<endl;
 assert(postcount==(weight==464&&nn==496?2:0));
 }
 }
}
