// Remaining plane, both uv coefficients zero. Compile beside check_balzero9.cpp.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main earlier_global_main
#include "check_balzero9.cpp"
#undef main
#pragma GCC diagnostic pop
using Key = array<int,4>;
int initial, baseprice, survived;
map<Key,pair<int,int>> counts;
vector<int> possible(int r,int H,int L){
    if (H==r+1 && L==r+1) return {r,r+1};
    if (H==r+2 && L==r+2) return {r+1};
    if (min(H,L)==r && max(H,L)==r+1) return {r};
    return {};
}
int scalar(int i,int k){
    int a[]={46,k==4?60:56,k==2?58:62,k==1?60:62,k?66:70};
    return a[i]/2;
}
void compare(int p,int d,int Ysum){
    initial++;
    Gl P=rows[mi[1]], R=rows[mi[2]], S=rows[mi[3]];
    const int H=R.i,L=S.i,K=R.k,G=S.k;
    assert(P.i==1 && P.k==4);
    bool f0=rows[ww[3]].p+rows[ww[3]].n==0;
    bool f1=rows[ww[2]].p+rows[ww[2]].n==0;
    int cost=baseprice+12*(p+d)+(f0||f1?2*p:0);
    auto margin=[&](int j){return 6256-cost-56*j-12*max(0,Ysum-2*j);};
    int nonmin=(256+R.m()+S.m()+(H==1?128:0))/8;
    assert(margin(nonmin)<0);
    for (int r=0;r<=3;r++)for(int s=0;s<=3;s++)if(r+s>=3)
    for (int t:possible(r,H,L))for(int w:possible(s,K,G)){
        if(t+w<4)continue;
        if(H==4 && L==4 && K==1 && G==1 && w)continue;
        if(H==4 && L==4 && min(K,G)==1 && t==3 && r==3)continue;
        if(P.p+P.n==128 && r && abs(R.p+R.n-S.p-S.n)==128)continue;
        int half=scalar(t,w);
        int left[]={10,11,12,s==0?15:14};
        int section=left[r];
        if (r==1&&t==1&&s==3&&w==3)section=13;
        int j=32+half+section;
        if(H==L && H==t+1)j=32+min(max(32,half)+section,half+max(16,section));
        int b=margin(j);
        if(b<0)continue;
        assert(d==0 && (f0||f1) && P.p+P.n==128 && Ysum<=2*j);
        auto &entry=counts[{H,L,K,G}];
        ++entry.first;entry.second=max(entry.second,b);survived++;
        Gl V=f0?R:S;
        if(V.i==4){assert(b<240 || (b<=320 && r==2 && H==4 && L==4));continue;}
        if(H==3 && L==3){
            assert(V.i==3 && (b<96 || (b==96 && r==2)));
            continue;
        }
        if(H==2&&L==3){
            assert(f0 && V.p==80 && V.n==112 && P.p==56 && S.k==2 &&
                   S.n-S.p==64 && p==20 && b<=120);
            continue;
        }
        assert(H==3 && L==4 && f0 && G==1);
        if(V.p+V.n==256){assert(b<216);continue;}
        assert(P.p==56 && V.p==80 && V.n==144 && S.p==56 && S.n==184 &&
               p==16 && b<=432);
    }
}
void sieve_recursive(int t,int sum){
 if(t==4){
  int p=(sum-256)/2;
  if(p<0||p>=best)return;
  int d=0,M=0;
  for(int i=0;i<4;i++){
   auto r=rows[ww[i]];
   int a=s[i]+p-(i?r.n:256-r.n);
   if(a%2||a<0||a>2*min(s[i],p))return;
   d+=r.p-(i?rows[mi[i]].p:0);
   M+=r.m();
  }
  d/=4;
  if(d<0||p+d+max(0,M/4-j2)>=best)return;
  for(int i=0;i<4;i++){
   int a=d;
   if(i)for(int j=1;j<=3;j++)if(j!=i)a-=(rows[ww[j]].p-rows[mi[j]].p)/2;
   if(a<0||a>h[i])return;
  }
  compare(p,d,M/4);
  return;
 }
 for(int i=0;i<N;i++){
  int v=t?rows[i].n:256-rows[i].n;
  if(sum+v>=256+2*best||abs(v-s[t])>=best)continue;
  bool can=true;
  for(int a=0;a<t;a++)if(!C[i][ww[a]][mi[a^t]])can=false;
  if(can)ww[t]=i,sieve_recursive(t+1,sum+v);
 }
}
void sieve(){
 setup();
 vector<int> v;
 for(int i=0;i<N;i++)if(rows[i].i>=1&&rows[i].k>=1&&rows[i].i+rows[i].k>=5)v.push_back(i);
 for(int x:v)for(int y:v)for(int z:v){
  if(x>y||y>z||rows[x].i!=1||rows[z].i==1||!C[x][y][z])continue;
  auto a=rows[x],b=rows[y],cc=rows[z];
  int J=(a.m()+b.m()+cc.m())*63;
  int p=(a.p+b.p+cc.p)/2,q=(a.n+b.n+cc.n)/2;
  int m=256-q;
  int mmax=0;
  for(int r=0;r<=16;r+=2)if(r*r<=m&&(r+4)*(r+4)>=m)mmax=max(mmax,(128*(m+r*(r+4))+2*r+3)/(2*r+4));
  int F=p*126+9*max(0,16*m-mmax);
  if(J+F>3128*18)continue;
  baseprice=F/9;
  j2=(J+251)/252;
  best=(3128*18-J-F)/108+1;
  mi[1]=x;mi[2]=y;mi[3]=z;
  for(int i=0;i<4;i++){s[i]=i?q-rows[mi[i]].n:256-q;h[i]=i?p-rows[mi[i]].p:256-p;}
  sieve_recursive(0,0);
 }
}
using Truth=unsigned long long;
Truth mono(int m){
    Truth y=0;
    for(int x=0;x<64;x++)if((x&m)==m)y|=1ULL<<x;
    return y;
}
void signs(){
    Truth Q=mono(3)^mono(12)^mono(48),C=mono(15)^mono(51)^mono(60);
    Truth basis[64]={};
    auto reduce=[&](Truth w){
        while(w&~Q){
            int p=63-__builtin_clzll(w&~Q);
            if(!basis[p]){basis[p]=w;return true;}
            w^=basis[p];
        }
        return false;
    };
    int rank=0;
    for(int m=0;m<64;m++)if(__builtin_popcount(m)<=3)rank+=reduce(mono(m));
    assert(rank==35);
    vector<Truth> options;
    for(int x=0;x<64;x++)if(!(Q>>x&1)){
        Truth w=C^(1ULL<<x);
        while(w&~Q){
            int p=63-__builtin_clzll(w&~Q);
            assert(basis[p]);w^=basis[p];
        }
        options.push_back(w);
    }
    int peak=0,tried=0;
    for(int A=0;A<4;A++)for(int d=1;d<64;d++)for(int c=0;c<2;c++){
        int mask[512]={},n=0,t=0;
        for(int x=0;x<512;x++){
            int p=(x&192)==192, r=Q>>(x&63)&1, v=(x>>8)&(c^__builtin_parity(x&(d+64*A)));
            n+=mask[x]=(!p && r && !v);
            t+=p^r^v;
        }
        if(n!=128 || t!=256)continue;
        for(Truth D:options){
            int a[512];
            for(int x=0;x<512;x++)a[x]=(D>>(x&63)&1)?-mask[x]:mask[x];
            for(int k=1;k<512;k*=2)for(int x=0;x<512;x++)if(!(x&k)){
                int y=a[x],z=a[x|k];a[x]=y+z;a[x|k]=y-z;
            }
            int total=0;for(int i:a)total+=abs(i);
            peak=max(peak,total/2);
            tried++;
        }
    }
    assert(peak==1652 && 2*(18*128-peak)>3*432);
    cout<<"128-point sign tests "<<tried<<" maximum half absolute sum "<<peak<<endl;
}
int main(){
    sieve();
    cout<<"Initial global assignments "<<initial<<", residual comparisons "<<survived<<endl;
    for(auto [k,v]:counts){
        for(int i:k)cout<<i;
        cout<<" count "<<v.first<<" maximum margin "<<v.second<<endl;
    }
    assert(initial==952);
    signs();
}
