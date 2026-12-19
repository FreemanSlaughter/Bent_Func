#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
constexpr int n=1024;
int ch[n],count14=0,count16=0,tensor=0,others=0,extra=0;
struct Gram{
 int a[11]={};
 void add(int u){u|=1024;for(int i=u;i;i&=i-1)a[countr_zero((unsigned)i)]^=u;}
 int reduce(){
 int r=0;
 for(int j=0;j<11;j++) {
   int k=r;
   while(k<11&&!(a[k]>>j&1))k++;
   if(k==11)continue;
   swap(a[k],a[r]);
   for(int i=0;i<11;i++)if(i!=r&&(a[i]>>j&1))a[i]^=a[r];
   ++r;
 }
 return r;
 }
};
struct Cut{
 int x,rank;
 Gram G;
 Cut(int x,const vector<int>&w,int d):x(x){
  for(int e:w)if(ch[e^d]==ch[e^d^x])G.add(e^d);
  Gram copy=G;
  rank=copy.reduce();
 }
};
using Mask=array<unsigned long long,16>;
using Row=array<int,17>;
Mask neg,positiveMask[n];
Row mat[n];
int dim;
bool restrictCut(const Cut& H, const array<int,3>& t, Mask& possible, int& target,bool last=false) {
 Gram g=H.G;
 int m=0;
 for(int a:t)if(ch[a^H.x]==1){g.add(a);++m;}
 if((last&&m!=3)||m==0)return false;
 int k=last?5:6+m;
 target=(last?22:14)+3-2*m;
 if(H.rank<k-m)return true;
 int r=g.reduce();
 if(r>k)return false;
 if(r==k){
   Mask allowed=positiveMask[H.x];
   int v=0;
   for(int j=1;j<(1<<k);j++){
      v^=g.a[countr_zero((unsigned)j)];
      if(v&1024) allowed[(v&1023)/64]|=1ULL<<(v&63);
   }
   int need=0;
   for(int j=0;j<16;j++){
     possible[j]&=allowed[j];
     need+=popcount(possible[j]);
   }
   if(need<29)return false;
 }
 return true;
}

bool feasible(Mask allowed,const Row& target,int l) {
 int pool[n],cnt=0;
 for(int j=0;j<16;j++)for(auto i=allowed[j];i;i&=i-1)pool[cnt++]=64*j+countr_zero(i);
 if(cnt<29)return false;
 Row z=target;
 for(int t=0;t<1024;t++){
  int cost[n];
  for(int i=0;i<cnt;i++){
   int x=pool[i];
   cost[x]=inner_product(z.begin(),z.begin()+l,mat[x].begin(),0);
  }
  if(cnt>29)nth_element(pool,pool+29,pool+cnt,[&](int a,int b){return cost[a]==cost[b]?a<b:cost[a]>cost[b];});
  Row dir=target;
  for(int i=0;i<29;i++)for(int j=0;j<l;j++)dir[j]-=mat[pool[i]][j];
  if(inner_product(z.begin(),z.begin()+l,dir.begin(),0)>0)return false;
  for(int j=0;j<l;j++)z[j]+=dir[j];
 }
 return true;
}
// The nonnegative coefficients at sites outside E only use the bound K <= 6.
// A negative coefficient is used solely at a site in E.
bool extraTest(const vector<int>& E,const Mask& possible,const array<int,3>& abc,
               const vector<int>& plusRows,const vector<int>& minusRows){
 int bound=0;
 int cost[n]={};
 for(int sign:{-1,1})for(int x:sign==1?plusRows:minusRows){
  bool marked=find(E.begin(),E.end(),x)!=E.end();
  if(!marked&&sign<0)return true;
  bound+=sign*(marked?(x==0?-26:14):6);
  for(int a:abc)bound-=sign*ch[a^x];
  for(int u=0;u<n;u++)cost[u]+=sign*ch[u^x];
 }
 vector<int> v;
 for(int u=0;u<n;u++)if(possible[u/64]>>(u%64)&1)v.push_back(cost[u]);
 sort(v.begin(),v.end());
 return v.size()>=29&&accumulate(v.begin(),v.begin()+29,0)<=bound;
}
void run(int index,vector<int>E,int i){
 int e=E[i],d=0;dim=E.size();
 for(int&x:E){x^=e; if(ch[x]<0)d^=x;}
 if(dim==14)++count14;else ++count16;
 vector<int> axes={0}, temp=E;
 for(int bit=0;bit<10;bit+=2)for(int j=1;j<=3;j++)axes.push_back(j<<bit);
 sort(axes.begin(),axes.end());sort(temp.begin(),temp.end());
 if(axes==temp){++tensor;return;} // Handled by the cubic tensor argument.
 vector<Cut> cuts;
 for(int x:E)if(x!=0)cuts.emplace_back(x,E,d);
 sort(cuts.begin(),cuts.end(),[](const auto&a,const auto&b){return a.rank==b.rank?a.x<b.x:a.rank>b.rank;});
 for(int u=0;u<n;u++)for(int j=0;j<dim-1;j++)mat[u][j]=ch[u^cuts[j].x];
 int surv=0;
 for(int a=0;a<n&&!surv;a++)if(ch[a]>0)for(int b=a+1;b<n;b++)if(ch[b]>0){
  int c=d^a^b;
  if(c<=b||ch[c]<0)continue;
  array<int,3> triple={a,b,c};
  Mask possible=neg;
  Row target{};
  bool ok=true;
  for(int j=0;j<dim-1;j++)if(!restrictCut(cuts[j],triple,possible,target[j])){ok=false;break;}
  if(!ok)continue;

  if(!feasible(possible,target,dim-1))continue;

  if(dim==14){
   bool found=false;
   for(int f=0;f<n;f++)if(find(E.begin(),E.end(),f)==E.end()){
    Mask pm=possible;
    if(!restrictCut(Cut(f,E,d),triple,pm,target[dim-1],true))continue;
    for(int u=0;u<n;u++)mat[u][dim-1]=ch[u^f];
    if(feasible(pm,target,dim)){found=true;break;}
   }
   if(!found)continue;
  }
  else {
   vector<int> remaining;
   for(int x:E)if(x!=0)remaining.push_back(x);
   if(!extraTest(E,possible,triple,{42,170,554,682},{34,162,546,674})||
      !extraTest(E,possible,triple,{1023},{})||
      !extraTest(E,possible,triple,{963,963},remaining)){++extra;continue;}
  }
  ++surv;
  if(surv>0)break;
 }
 if(surv){++others;cout<<"No exclusion for model "<<index<<endl;}
}
int main(){
 for(int i=0;i<n;i++){ch[i]=(popcount((i&(i>>1))&341u)&1)?-1:1;if(ch[i]<0)neg[i/64]|=1ULL<<(i&63);}
 for(int x=0;x<n;x++)for(int u=0;u<n;u++) if(ch[u^x]>0)positiveMask[x][u/64]|=1ULL<<(u&63);
 int idx,s,i;
 while(cin>>idx>>s>>i){
  vector<int>E(s);
  for(auto&x:E)cin>>x;
  run(idx,E,i);
 }
 cout<<"Distinguished positions checked on 14 and 16 points: "<<count14<<" and "<<count16<<endl;
 cout<<"Models set aside for tensor argument: "<<tensor<<endl;
 cout<<"Triples excluded by extra weighted sums: "<<extra<<endl;
 cout<<"Unresolved placements: "<<others<<endl;
 return !(count14==8&&count16==204&&tensor==1&&others==0);
}
