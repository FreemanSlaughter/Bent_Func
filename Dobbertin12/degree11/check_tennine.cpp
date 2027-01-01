// Weight 464, biased T and nonconstant affine radical difference of F.
// Standard C++17. Keep assertions enabled.
#include<bits/stdc++.h>
using namespace std;
int wt(int x){return __builtin_popcount(x);}
int signum(int x){return (x>0)-(x<0);}
int m(int x){return wt(x)/2;}
int q(int x){return (m(x)+4)%2;}
int B(int x){return 1^((wt(x)&3)==3)^((wt(x)&4)==4);}
int ceiling(int n){return 136*n+63488-112*464-256;}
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
int clip(array<int,512> v,const array<int,512>& signs){
 array<int,512>x,w=v,loss;
 wh(w);
 for(int i=0;i<512;i++) x[i]=abs(w[i])>16 ? signum(w[i]):0;
 wh(x);int ext=0;
 for(int i=0;i<512;i++){
  int bound=v[i]?(v[i]*x[i]>0?18:14):(signs[i]<0?12:16);
  loss[i]=abs(x[i])-bound;ext=max(ext,loss[i]);
 }
 int best=0;
 for(int d=1;d<=ext;d++){
  if(find(loss.begin(),loss.end(),d)==loss.end())continue;
  int sum=0;array<int,512> t{};
  for(int i=0;i<512;i++)if(loss[i]>=d)t[i]=signum(x[i]),sum+=loss[i];
  wh(t);
  int add=1<<30;
  for(int i=0;i<512;i++)if(t[i]){
   int a=abs(abs(w[i])-16)*8*sum;
   add=min(add,(a+abs(t[i])-1)/abs(t[i]));
  }
  best=max(best,add);
 }
 return best;
}

void nine(){
 auto d=basis<512>();Scan<8>S;
 for(int a:{2,4,6}){
  int l=(1<<a)-1;
  for(int e:{0,1})for(int bit:{0,1}){
   int h=l&-l,s=0;
   for(int i=0;i<512;i++){
    int x=d[i]%h+2*(d[i]-d[i]%h);x|=h*(__builtin_parity(l&x)^e);
    int active=q(x)^bit;s+=active;
    S.A[i]=(1-active)*(1-2*B(x));S.Y[i]=active*(1-2*B(x));
   }
   int cap=s==256 ? 71 : 58;
   int kmin=999,z=999999,nz=z,nn=z,forms=0;
   int budget=s==240?30848:s==256?35712:32640;
   int lower=s==256?(a==2?20:a==4?34:36):20;
   assert(cap+1+lower>(budget-14976)/224 || (lower==20&&cap==71));
   S.run(cap,[&](int k,auto g){
    forms++;
    if(a==2&&s==256)assert(k%4==2);
    for(int i=0;i<512;i++)g[i]*=S.Y[i];
    wh(g);
    int extra=64*s;
    for(int a:g)extra-=8*max(0,abs(a)-16);

    assert(extra>=0);
    kmin=min(kmin,k);
    nz=min(nz,extra+224*(k+20)+192*max(0,64-min(k,s==256?40:48))+12288);
    z=min(z,extra+224*(k+lower)+14976);
    nn=min(nn,extra+224*(k+lower)+192*max(0,128-k));
   });
   cout<<"normal "<<a<<" level "<<e<<" flip "<<bit<<" active "<<s<<" min "<<kmin<<" cases "<<forms<<" margins "<<nn-budget<<" "<<nz-budget<<" "<<z-budget<<endl;
   assert(nn>budget && nz>budget && z>budget);
   if(s==240)assert(kmin>=(a==2?20:a==4?34:36));
  }
 }
}
void special(){
 int checks=0,margin=1<<30;
 for(int l=1;l<1024;l++)if(wt(l)!=5&&wt(l)!=6)
 for(int b:{0,1}){
  array<int,512> w{},signs{};
  int j=0,p=0;
  for(int x=0;x<1024;x++)if(__builtin_parity(l&x)==b){
    signs[j]=1-2*B(x);w[j]=signs[j]*q(x);p+=q(x);j++;
  }
  assert(j==512 && (p==240||p==256));
  int cost=224*66+12288+64*p+clip(w,signs);
  wh(w);for(int t:w)cost-=8*max(0,abs(t)-16);
  int room=p==240?30848:35712;
  checks++;margin=min(margin,cost-room);
 }
 cout<<"special normals "<<checks<<" minimum margin "<<margin<<endl;
 assert(margin>0);
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 int t=0,w=0;
 for(int x=0;x<1024;x++)t+=q(x),w+=B(x);
 assert(t==496&&w==232);
 special();nine();
}
