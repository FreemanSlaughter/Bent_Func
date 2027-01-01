// Switching case. Compile in the directory containing check_cells532.cpp.
#define main oldcellsmain
#include "check_cells532.cpp"
#undef main
using vec=array<int,1024>;
void fw(vec& a){
 for(int h=1;h<1024;h<<=1){
  for(int j=0;j<1024;j+=2*h)for(int k=j;k<j+h;k++){
    int v=a[k],w=a[k+h]; a[k]=v+w;a[k+h]=v-w;
  }
 }
}
long long norm1(vec a){fw(a);long long s=0;for(int x:a)s+=abs(x);return s;}
int nrows,nspecial,neven,nodd,high,failed;
void report(const char* label){
 cout<<label<<" tuples "<<nrows<<" sparse "<<nspecial<<" even "<<neven<<" odd "<<nodd<<" maximum steps "<<high<<" failed "<<failed<<endl;
 assert(!failed);
 nrows=nspecial=neven=nodd=high=0;
}
bool odd(const vec& V,const vec& K,int rem){
 // V=S on q=M=1, zero elsewhere. Search for an explicit integral witness.
 vec w{},sum{};const int cap=1500;int tar=0;
 for(int i=0;i<1024;i++)if(V[i]){
  w[i]=cap*V[i];tar+=cap*(36-8*K[i]);
 }
 long long st=0;
 for(int it=1;it<=180;it++){
  vec a=w;fw(a);long long n=0;
  for(auto& x:a){n+=abs(x);x=(x>0)-(x<0);}
  for(int i=0;i<1024;i++)sum[i]+=w[i];
  st+=tar;
  if(4*(tar-n)>1LL*rem*cap || 4*(st-norm1(sum))>1LL*it*rem*cap){
   high=max(high,it); return true;
  }
  fw(a);tar=0;
  for(int i=0;i<1024;i++)if(V[i]){
    int r=36-8*K[i];int p=clamp(r+V[i]*(w[i]-a[i]),0,cap);
    w[i]=V[i]*p;tar+=p*r;
  }
 }
 return false;
}
void scan(int g,int h,int z,int* I,int charge=0,int mask=15,vector<int> slopes={}){
 nrows++;auto [a0,u0]=eval(g);
 vec K,R;int t=0,c=0;
 for(int j=0;j<1024;j++){
  int e=j>>8,x=j&255;
  K[j]=A[x]^(a0[x]&&(mask>>e&1))^__builtin_parity(x&I[e])^(I[e]>>8);
  R[j]=Q[x]^__builtin_parity(x)^(h==2||(h==1&&e>=2));
  t+=R[j];c+=K[j]*(1-R[j]);
 }
 assert(c==z&&t==480+32*h);
 if(c==40){
  assert(h==0&&(g==0||g==(1<<28)-1));
  for(int j=0;j<1024;j++)assert(K[j]==(A[j&255]^(g?R[j]:0)));
  nspecial++;return;
 }
 for(int a=0;a<2048;a++)if(a&255){
  if(!slopes.empty()&&find(slopes.begin(),slopes.end(),a&255)==slopes.end())continue;
  vec W,V;int n=0,p=0;
  for(int j=0;j<1024;j++){
    int l=j>=768;
    int m=l^__builtin_parity(j&a)^(a>>10);
    int q=m^R[j];n+=q;p+=q*(1-m);
    W[j]=q*(1-m)*(1-2*(K[j]^l));
    V[j]=q*m*(2*K[j]-1);
  }
  assert(n==496||n==528);
  int rem=152*n+63232-112*532-16*512-96*t-224*c-192*charge;
  if(rem<0)continue;
  fw(W);int delta=64*p;
  for(auto w:W)delta-=4*max(0,abs(w)-16);
  assert(delta>=0);rem-=delta;neven++;
  if(rem<0)continue;
  nodd++;
  if(!odd(V,K,rem)){if(failed<10)cout<<g<<" "<<h<<" "<<a<<" "<<rem<<endl;failed++;}
 }
}
int main(){
 init(); setup();
 for(int charged:{0,29}){
 for(auto gg:orbs) {
  int g=gg[0];
  auto [a,z]=eval(g);
  b Q1=Q^Y[255];
  int mi[2]={999,999},wt[2][512]={};
  for(int j=0;j<2;j++)for(int i=0;i<512;i++) {
    b F=A^a^Y[i&255]; if(i&256)F.flip();
    int k=(F&(j?Q1:~Q1)).count();
    mi[j]=min(mi[j],k);wt[j][i]=k;
  }
  for(int h=0;h<3;h++){
    int bound=(charged?vector<int>{107,93,87}:vector<int>{132,118,104})[h],lo=(4-2*h)*mi[0]+2*h*mi[1];
    if(lo>bound)continue;
    int J[4]={int(h==2),int(h==2),int(h>0),int(h>0)};
    int I[4]={};
    auto search=[&](auto&&self,int t,int x,int lb)->void{
      if(t==4){
       if(bool(x&255)!=bool(charged))return;
       if(charged)assert(lb>=88);
       scan(g,h,lb,I,charged);
       return;
      }
      for(int i=t?((J[t]==J[t-1])?I[t-1]:0):0;i<512;i++) {
       int c=lb+wt[J[t]][i]-mi[J[t]];
       if(c>bound)continue;
       I[t]=i;
       self(self,t+1,x^i,c);
      }
    };
    search(search,0,0,lo);
  }
 }
  report(charged?"Single section":"Zero H");
 }
 // Two section polars. Compute the 8-bit floors at the same time.
 for(auto gg:orbs) {
  int g=gg[0];auto [a,z]=eval(g);
  vector<int> span={0};
  for(int i=0;i<8;i++){
   int r=0;for(int j=0;j<8;j++)if(j!=i&&edge(g,i,j))r|=1<<j;
   if(find(span.begin(),span.end(),r)==span.end()){
     int m=span.size();for(int k=0;k<m;k++)span.push_back(span[k]^r);
   }
  }
  b Q1=Q^Y[255];
  int mi[2][2]={{256,256},{256,256}},wt0[2][2][512];
  for(int p=0;p<2;p++)for(int j=0;j<2;j++)for(int i=0;i<512;i++){
   b F=A^Y[i&255];if(p)F^=a;if(i&256)F.flip();
   int u=(F&(j?Q1:~Q1)).count();
   wt0[p][j][i]=u;mi[p][j]=min(mi[p][j],u);
  }
  assert(mi[1][0]>=10&&mi[1][1]>=20);
  if(g&&g!=(1<<28)-1)assert(mi[1][0]>=24);
  if(span.size()!=4)continue;
  for(int mask=0;mask<16;mask++)if(wt(mask)==2)for(int h=0;h<3;h++){
   int J[4]={int(h==2),int(h==2),int(h>0),int(h>0)};
   int I[4]={},lb=0,limit=vector<int>{93,80,66}[h];
   for(int i=0;i<4;i++)lb+=mi[mask>>i&1][J[i]];
   if(lb>limit)continue;
   auto search=[&](auto&&self,int t,int lb)->void{
    if(t==4){scan(g,h,lb,I,45,mask,span);return;}
    int p=mask>>t&1,j=J[t];
    for(int i=0;i<512;i++){
     int val=lb+wt0[p][j][i]-mi[p][j];if(val>limit)continue;
     I[t]=i;self(self,t+1,val);
    }
   };
   search(search,0,lb);
  }
 }
 report("Two section polars");
}
