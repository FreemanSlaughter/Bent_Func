#define main oldmain
#include "level8_scan.cpp"
#undef main
struct item{
 int mask,wt;vector<int> labels[129];
};
item build(int pol,int lev,int m){
 item u;
 int low=256;u.mask=pol;
 int f[256];
 for(int y=0;y<16;y++)for(int x=0;x<16;x++){
   int i=y*16+x;
   int sgn=s[pol&63][x]*s[pol>>6&63][y];
   sgn*=1-2*dot(x*0x1111,(pol>>12)&(((y&1)?15:0)|((y&2)?240:0)|((y&4)?3840:0)|((y&8)?61440:0)));
   f[i]=(Q(i)==lev)*(1-2*V[i])*sgn;
 }
 fwt(f,256);
 for(int i=0;i<256;i++){
  int w=(128+(lev?-8:8)-abs(f[i]))/2;
  if(w>=m){low=min(low,w);u.labels[w].push_back(i+(f[i]<0?256:0));}
 }
 u.wt=low;return u;
}
struct item2{int p,w,t,l;};
int main(int argc,char**argv){
 for(int i=0;i<16;i++){
  int k=0;
  for(int m=1;m<16;m++)if(__builtin_popcount(m)==2){P[i]|=((i&m)==m)<<k;k++;}
  for(int a=0;a<64;a++)s[a][i]=1-2*dot(P[i],a);
 }
 int j=0,h,e,n,cap=atoi(argv[1]);while(cin>>h>>e>>n){
  j++;
  for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}

  vector<item2>D[2];
  for(int t=0;t<2;t++){
   ifstream f("set"+to_string(j)+to_string(t));assert(f);int pol;
   while(f>>pol){
    auto u=build(pol,t,h);for(int w=h;w<=cap/2-h;w+=2)for(int a:u.labels[w])D[t].push_back({pol,w,t,a});
   }
   cout<<j<<" level "<<t<<" records "<<D[t].size()<<endl;
  }
  for(int b=0;b<=1;b++){
   int limit=min(cap,b?82:86);int n=b?528:496;
   map<int,int> totals;int trial=0;ofstream dst("g"+to_string(j)+to_string(b));
   for(int t=0;t<2;t++) for(int u=0;u<2;u++){
    int v=1^e^t^u;if(e+t+u+v!=1+2*b)continue;
    for(auto a:D[t])if(h+3*a.w<=limit)
    for(auto c:D[u])if(a.w<=c.w&&h+a.w+2*c.w<=limit){
     trial++;int w=limit-h-a.w-c.w;
     auto d=build(a.p^c.p,v,c.w);
     for(int l=c.w;l<=w;l+=2)for(int z:d.labels[l]){
      int total=h+a.w+c.w+l;totals[total]++;
      dst<<total<<" "<<a.t<<" "<<a.p<<" "<<a.l<<" "<<c.t<<" "<<c.p<<" "<<c.l<<" "<<v<<" "<<d.mask<<" "<<z<<'\n';
     }
    }
   }
   cout<<j<<" n "<<n<<" trials "<<trial<<" ";for(auto [a,b]:totals)cout<<a<<"@"<<b<<" ";cout<<endl;
  }
 }
}
