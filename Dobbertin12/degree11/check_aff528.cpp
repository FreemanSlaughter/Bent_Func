// Weight 528, biased T and nonzero affine radical difference of F.
// Standard C++17. Keep assertions enabled.
#include<bits/stdc++.h>
using namespace std;
int wt(int x){return __builtin_popcount(x);}
int signum(int x){return (x>0)-(x<0);}
int m(int x){return (wt(x&15)+1)/2+(wt((x>>4)&15)+1)/2-(wt(x>>8)+1)/2;}
int q(int x){return (m(x)+4)%2;}
int B(int x){return (m(x)+5)%4<2;}
int ceiling(int n){return 136*n+63488-112*528-256;}
template<size_t N> void wh(array<int,N>& a){
 for(int k=1;k<int(N);k*=2)for(int i=0;i<int(N);i+=2*k)
  for(int l=i;l<i+k;l++){int x=a[l],y=a[l+k];a[l]=x+y;a[l+k]=x-y;}
}
using Wide=array<int,1024>;
int f[64]; // evaluation vectors of quadratic monomials
template<int cells> struct Scan{
 using W=array<int,64*cells>;
 using Row=array<int,64>;
 W A,Y;
 int size,limit,u;
 array<Row,cells> values,loss,order;
 int slope[cells],ordercells[cells];
 vector<array<int,cells>> signs;
 Scan(){
  int d=wt(cells-1);
  for(int mask=0;mask<(1<<(d*(d+1)/2));mask++){
   array<int,cells> row;
   for(int i=0;i<cells;i++){
    int v=0,k=0;
    for(int a=1;a<cells;a++)if(wt(a)<=2)v^=((i&a)==a)&(mask>>(k++)&1);
    row[i]=1-2*v;
   }
   signs.push_back(row);
  }
 }
 template<typename Test> void check(Test& test){
  for(auto& row:signs){
   int corr=0;
   for(int i=0;i<cells;i++)corr+=row[i]*values[i][slope[i]];
   int h=(size-abs(corr))/2;
   if(h>limit)continue;
   W g{};
   for(int i=0;i<cells;i++)for(int x=0;x<64;x++)
    g[64*i+x]=row[i]*signum(corr)*(1-2*__builtin_parity((u&f[x])^(slope[i]&x)));
   test(h,g);
  }
 }
 // Assign the linear slopes on an affine basis of the quotient first.
 // All intervening slopes are determined by addition.
 template<int k,typename Test> void search(int room, Test& test){
  if constexpr(k==cells)check(test);
  else {
   int i=ordercells[k];
   if constexpr(!(k&(k-1))){
    for(int j:order[i]){
     int r=room-loss[i][j];if(r<0)break;
     slope[i]=j;search<k+1>(r,test);
    }
   }else{
    int a=k&-k;
    int j=slope[ordercells[0]]^slope[ordercells[a]]^slope[ordercells[k^a]];
    room-=loss[i][j];
    if(room>=0){slope[i]=j;search<k+1>(room,test);}
   }
  }
 }
 template<typename Test>void run(int bound,Test test){
  size=0;limit=bound;for(int x:A)size+=abs(x);
  assert(size>2*limit);
  for(u=0;u<32768;u++){
   int s[64],mx[cells]={},total=0;
   for(int x=0;x<64;x++)s[x]=1-2*__builtin_parity(u&f[x]);
   for(int i=0;i<cells;i++){
    for(int x=0;x<64;x++)values[i][x]=s[x]*A[64*i+x];
    wh(values[i]);for(int w:values[i])mx[i]=max(mx[i],abs(w));total+=mx[i];
   }
   if(total<size-2*limit)continue;
   // A small number of near-optima is convenient for early branching.
   int score[cells]={},ids[cells];
   for(int i=0;i<cells;i++){
    ids[i]=i;
    for(int j=0;j<64;j++){
     order[i][j]=j;loss[i][j]=(mx[i]-abs(values[i][j]))/2;
     score[i]+=1<<max(0,12-2*loss[i][j]);
    }
    sort(order[i].begin(),order[i].end(),[&](int a,int b){return loss[i][a]<loss[i][b];});
   }
   sort(ids,ids+cells,[&](int a,int b){return score[a]<score[b];});
   ordercells[0]=ids[0];
   for(int k=1;k<cells;k*=2){
    int i=0;
    while(find(ordercells,ordercells+k,ids[i])!=ordercells+k)i++;
    for(int j=0;j<k;j++)ordercells[k+j]=ids[i]^ordercells[0]^ordercells[j];
   }
   search<0>((total-size)/2+limit,test);
  }
 }
};
template<int N> array<int,N> basis(){
 // Reproducible invertible linear map, only affecting running time.
 mt19937 g(17);
 array<int,N>d;iota(d.begin(),d.end(),0);
 for(int r=0;r<100;r++){
  int a=g()%wt(N-1),b=g()%wt(N-1);if(a==b)continue;
  for(int&x:d)x^=(x>>a&1)<<b;
 }
 return d;
}
// Check all hyperplanes L=0 for which a nonzero D' can still fit.
void nine(){
 int high=1<<30,low=high,rows=0,forms=0;
 auto d=basis<512>();Scan<8>S;
 for(int a=0;a<=2;a++)for(int b=0;b<=a;b++)for(int c=0;c<=1;c++){
  int l=(1<<a)-1+16*((1<<b)-1)+256*c;
  if(!l)continue;
  for(int e:{0,1})for(int bit:{0,1}){
   int h=l&-l,s=0;
   for(int i=0;i<512;i++){
    int x=d[i]%h+2*(d[i]-d[i]%h);x|=h*(__builtin_parity(l&x)^e);
    int active=q(x)^bit;s+=active;
    S.A[i]=(1-active)*(1-2*B(x));S.Y[i]=active*(1-2*B(x));
   }
   if(s!=256&&s!=272)continue;
   rows++;
   int room=(s==256?28544:25472)-9216;
   int cap=(room-20*224)/224;
   S.run(cap,[&](int k,auto g){
    forms++;for(int i=0;i<512;i++)g[i]*=S.Y[i];
    wh(g);
    int extra=64*s;
    for(int a:g)extra-=8*max(0,abs(a)-16);
    assert(extra>=0);
    int nz=extra+224*(k+20)+192*max(0,64-k);
    int z=extra+224*max(66,k+20);
    assert(nz>room&&z>room);
    int& best=s==256?high:low;
    best=min(best,min(nz,z)-room);
   });
  }
 }
 cout<<"Nine-bit restrictions "<<rows<<" quadratic corrections "<<forms
     <<" margins for 256,272 "<<high<<" "<<low<<endl;
}
// On the affine hyperplane L=1 use the odd projection of X.
// Test a signed sum of large Walsh coefficients of the desired pattern.
bool odd(const Wide& L,const Wide& active,const Wide& signs,int room){
 array<int,512> v{},mask{};int k=0;
 for(int i=0;i<1024;i++)if(L[i]){
  mask[k]=!active[i]; // active here is T+L
  v[k]=mask[k]?2+16*signs[i]:-14;k++;
 }
 assert(k==512);
 auto W=v;wh(W);
 for(int cutoff=512;cutoff<=2048;cutoff+=64){
  array<int,512> coef{};int sum=0;
  for(int j=1;j<512;j++)if(abs(W[j])>cutoff){
   coef[j]=signum(W[j]);sum+=abs(W[j])-512;
  }
  if(!sum)break;
  wh(coef);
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
void ten(int nprime){
 auto d=basis<1024>();Scan<16>S;
 Wide active;
 for(int i=0;i<1024;i++){
  int x=d[i],v=q(x)^(nprime==496);
  S.A[i]=(1-v)*(1-2*B(x));S.Y[i]=v*(1-2*B(x));active[i]=v;
 }
 Wide T=active;wh(T);assert(T[0]==nprime);
 int limit=nprime==496?127:113;
 int first=1024,cnt=0,trials=0,late=0,fail=0;
 S.run(limit,[&](int h,auto g){
  first=min(first,h);cnt++;
  Wide W,r;
  for(int i=0;i<1024;i++)r[i]=g[i]*(S.A[i]+S.Y[i]), W[i]=g[i]*S.Y[i];
  wh(W);
  for(int b=1;b<1024;b++)for(int m=0;m<2;m++){
   int p=(nprime+(m?-T[b]:T[b]))/2;
   int n=512-nprime+2*p;
   assert(n==496||n==528);
   int base=112*(512+p-n)+224*h;
   if(base+80*p>ceiling(n))continue;
   trials++;
   int cost=base+144*p;
   for(int i=0;i<1024;i++)cost-=2*max(0,abs(W[i]+(m?-W[i^b]:W[i^b]))-32);
   if(cost>ceiling(n))continue;
   late++;Wide L;
   for(int i=0;i<1024;i++)L[i]=m^__builtin_parity(i&b);
   if(!odd(L,active,r,ceiling(n)-cost))fail++;
  }
 });
 cout<<"T+L weight "<<nprime<<" cap "<<limit<<" min "<<first<<" corrections "<<cnt
     <<" hyperplanes "<<trials<<" odd tests "<<late<<" unresolved "<<fail<<endl;
 assert(!fail&&first==(nprime==496?90:86));
}
#ifndef AFF528_LIBRARY
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 int t=0,w=0;
 for(int x=0;x<1024;x++)t+=q(x),w+=B(x);
 assert(t==528&&w==264);
 nine();ten(496);ten(528);
}
#endif
