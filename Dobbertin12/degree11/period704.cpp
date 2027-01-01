// Low-dimensional phase comparison. See period704.md.
#include "high640pairs.cpp"
#include "moment688.cpp"
using V=vector<int>;
int d,n;
int W[2048],Q[7][256][2048];
int par(int x){return __builtin_parity(x);}
void init(V A){
 for(int x=0;x<2048;x++){
     W[x]=0;
     for(int t:A)W[x]^=(x&t)==t;
 }
 for(int i=1,k=0;i<11;i++)for(int j=0;j<i;j++,k++){
     int t=(1<<i)|(1<<j);
     for(int x=0;x<2048;x++)Q[k/8][1<<(k%8)][x]=(x&t)==t;
 }
 for(int k=0;k<7;k++)for(int j=1;j<256;j++)if(j&(j-1))
     for(int x=0;x<2048;x++)Q[k][j][x]=Q[k][j&-j][x]^Q[k][j&(j-1)][x];
 moments688::init_moments(A.data(),A.size());
}
int peak;
int spec(U g){
 int h[2048];
 for(int i=0;i<2048;i++){
   int s=W[i];for(int j=0;j<7;j++)s^=Q[j][255&(g>>(8*j))][i];
   h[i]=1-2*s;
 }
 for(int j=1;j<2048;j*=2)for(int k=0;k<2048;k+=2*j)for(int l=k;l<k+j;l++){
   int a=h[l],b=h[l+j];h[l]=a+b;h[l+j]=a-b;
 }
 int s=0,t=1179*64;peak=0;
 for(int &x:h){
     x=abs(x);peak=max(peak,x);
     s+=x;t+=max(0,x-64);
 }
 int mid=1179*32;
 for(int x:h)mid+=max(0,x-32);
 return min({s,t,mid})/32-128-4*310;
}
struct Cut{
 int v[8],P[8];
 struct Rec{int key,cost;};
 vector<Rec> cache;
 Cut(int a,int b,int c):cache(1024){
    int L[8],D[2048]={},m=0;
    for(int x=n-1;x>=0;--x)L[par(a&x)+2*par(b&x)+4*par(c&x)]=x;
    for(int x=1;x<2048;x++)if(!D[x]&&!par(a&x)&&!par(b&x)&&!par(c&x)){
        v[m++]=x;
        // Greedy least representatives have increasing leading bits.
        for(int s=0;s<x;s++)if(s==0||D[s])D[s^x]=1;
    }
    assert(m==8);
    for(int i=0;i<8;i++)P[i]=polar(W,L[i]);
 }
 int polar(int *w,int x)const{
    int p=0;
    for(int i=1,k=0;i<8;i++)for(int j=0;j<i;j++,k++)
       p^=(w[x]^w[x^v[i]]^w[x^v[j]]^w[x^v[i]^v[j]])<<k;
    return p;
 }
 bool valid(){
   for(int i=0;i<8;i++)if(polar(W,v[i])!=P[0])return false;
   return true;
 }
 int test(int *q){
     int p=polar(q,0)^P[0];
     auto &r=cache[(uint32_t(p)*2654435761u)>>22];
     if(p+1!=r.key){
       int z[8];for(int i=0;i<8;i++)z[i]=P[i]^p;
       r={p+1,evalcut(z)};
     }
     return r.cost;
 }
};
vector<Cut> cuts;
void build(){
 for(int a=1;a<n;a++)for(int b=a+1;b<n;b++)if((a^b)>b)
 for(int c=b+1;c<n;c++)if(min({a^c,b^c,a^b^c})>c){
    Cut u(a,b,c);
    if(u.valid())cuts.push_back(move(u));
 }
}
int main(int argc,char**argv){
 setup();
 ifstream f(argv[1]);int m;f>>d>>m;n=1<<d;
 V A(m);for(int &a:A)f>>a;
 assert(f && d>=6 && d<=8); init(A);build(); assert(cuts.size()>=8);
 int cnt[5]={};
 for(U g;cin>>g;){
    cnt[0]++;
    int e=spec(g);
    if(e<144)continue;
    cnt[1]++;
    int q[2048];
    for(int i=0;i<2048;i++){
      q[i]=W[i];for(int j=0;j<7;j++)q[i]^=Q[j][255&(g>>(8*j))][i];
    }
    int lo=144;
    for(int j=0;j<8;j++)lo=max(lo,cuts[j].test(q));
    if(lo>e)continue;
    cnt[2]++;
    lo=max(lo,3*moments688::moment_floor(g));
    if(lo>e)continue;
    cnt[3]++;
    for(int j=8;j<cuts.size()&&lo<=e;j++)lo=max(lo,cuts[j].test(q));
    if(lo>e)continue;
    cnt[4]++;
    cout<<g<<" "<<e<<" "<<lo<<" "<<peak<<"\n";
 }
 cerr<<cuts.size();for(int k:cnt)cerr<<' '<<k;cerr<<endl;
}
