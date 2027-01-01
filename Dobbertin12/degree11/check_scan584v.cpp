// Level scans for class I at weight 584, biased T.  See biased584v.md.
// Adapted from check_scan576.cpp.  Standard C++17.  Keep assertions enabled.
#define AFF528_LIBRARY
#include "check_aff528.cpp"
const int WEIGHT=584, LARGE=28, SMALL=6, NORMAL=30;
int Q0(int x){return ((wt(x)+1)/2-1)&1;}
int L(int x){return x&1&(1^wt(x&NORMAL));}
int Bzero(int x){int m=((wt(x)+1)/2-1)&3;return m==0||m==3;}
int a(int x,int mask){return __builtin_parity(x&mask)^(mask>>10);}
int budget(int n,int m,int u){return 152*n+63232-112*WEIGHT-16*m-96*u;}
int base;   // weight of q0+L
set<array<int,3>> survivors;
// All K=B+L(q0+alpha) plus quadratic or lower words, counted on R=0 for
// R=q0+L plus a constant of weight u.
void process(int mask,int u){
 auto d=basis<1024>(); Scan<16> scan;
 int weight=0;
 for(int i=0;i<1024;i++){
  int x=d[i],h=L(x),R=Q0(x)^h^(u!=base);
  int b=Bzero(x)^(h&(Q0(x)^a(x,mask)));
  scan.A[i]=(1-R)*(1-2*b);
  scan.Y[i]=R*(1-2*b);weight+=R;
 }
 assert(weight==u);
 int cap=(budget(528,256,u)-SMALL*192-1024)/224;
 assert(cap==(u==496?108:94));
 int count=0,late=0,best=-999999;map<int,int>hist;
 scan.run(cap,[&](int z,auto g){
  count++;hist[z]++;
  assert(z==66||z>=86);
  if(z==66)assert(mask==0&&u==496);
  for(int msk=0;msk<2048;msk++){
    int n=0,m=0;Wide W;
    for(int j=0;j<1024;j++){
     int x=d[j],M=L(x)^a(x,msk);
     n+=M^int(scan.Y[j]!=0);m+=M;
     W[j]=(1-M)*scan.Y[j]*g[j];
    }
    assert(n==496||n==528);
    assert(m==256||m==512||m==768);
    int room=budget(n,m,u)-z*224-SMALL*192;
    if(room<1024)continue;
    int de=32*(n+u-m);wh(W);for(int v:W)de-=4*max(0,abs(v)-16);
    assert(de>=1024);
    best=max(best,room-de);
    if(room>=de){
     late++;
     assert(z==66&&mask==0&&u==496&&n==528&&m<=512);
     survivors.insert({msk,m,room-de});
    }
  }
 });
 if(mask==0&&u==496)assert(hist[66]==2&&late==92);
 else assert(late==0);
 cout<<"level alpha "<<mask<<" u "<<u<<" cap "<<cap<<" words "<<count<<" late "<<late
     <<" gap "<<(best==-999999?0:best)<<" hist";
 for(auto [x,y]:hist)cout<<" "<<x<<":"<<y;cout<<endl;
}
// m=256 and W' at least LARGE: all A=B plus quadratic or lower words.
void light(int n,int mask,int bit){
 auto d=basis<1024>();Scan<16>S;
 int u=0,z=0;
 for(int i=0;i<1024;i++){
  int x=d[i],T=Q0(x)^(n==528),M=L(x)^a(x,mask)^bit;
  u+=T^M;z+=M;
  S.A[i]=(1-M)*(1-T)*(1-2*Bzero(x));S.Y[i]=(1-M)*T*(1-2*Bzero(x));
 }
 assert(z==256&&(u==496||u==528));
 int room=budget(n,z,u)-LARGE*192;
 int cap=(room-224*4-1024)/224;
 int count=0,best=1<<28;
 S.run(cap,[&](int h,auto g){
  count++;
  Wide W;int delta=0;
  for(int i=0;i<1024;i++){W[i]=g[i]*S.Y[i];delta+=64*abs(W[i]);}
  wh(W);
  for(int a:W)delta-=4*max(0,abs(a)-16);
  int cost=224*(h+4)+delta;
  best=min(best,cost);assert(cost>room);
 });
 cout<<"light n "<<n<<" mask "<<mask<<" u "<<u<<" cap "<<cap<<" words "<<count
     <<" room "<<room<<" least cost "<<(count?best:-1)<<endl;
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 int t=0,w=0,l=0;base=0;
 for(int x=0;x<1024;x++)t+=Q0(x),w+=Bzero(x),l+=L(x),base+=Q0(x)^L(x);
 assert(t==496&&w==232&&l==256&&base==528);
 // Budget arithmetic quoted in the note.
 assert(budget(528,256,496)==26368&&budget(528,512,496)==22272&&budget(528,768,496)==18176);
 assert(budget(528,512,528)==19200&&budget(496,512,496)==17408&&budget(496,512,528)==14336);
 assert(192*66+32*8+192*LARGE+1024>budget(528,768,496));
 assert(192*66+32*16+192*LARGE+1024>budget(528,512,528));
 assert(224*4+192*128+192*SMALL+1024>budget(528,256,496));
 assert(192*128>budget(528,512,496)&&192*96>budget(528,768,496));
 assert((budget(528,512,496)+224*48-192*64-192*SMALL-1024)/224==82);
 assert((budget(528,512,528)+224*48-192*64-192*SMALL-1024)/224==69);
 assert((budget(496,512,496)+224*48-192*64-192*SMALL-1024)/224<66);
 assert((budget(528,768,496)+224*48-192*64-192*SMALL-1024)/224<66);
 for(int n:{496,528})for(int mask:{0,1,NORMAL,NORMAL+1})light(n,mask,mask==NORMAL);
 for(int u:{496,528})for(int r=0;r<=2;r++)for(int b=0;b<=5;b++)
  process(2*((1<<r)-1)+32*((1<<b)-1),u);
 int quarter=0,half=0;
 for(auto s:survivors)(s[1]==256?quarter:half)++;
 assert(quarter==1&&half==45&&survivors.size()==46);
 cout<<"survivors with d=0: C=66, u=496, n=528, masks of M: "<<quarter<<" with m=256 and "
     <<half<<" with m=512"<<endl;
}
