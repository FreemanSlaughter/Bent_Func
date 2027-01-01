#define AFF528_LIBRARY
#include "check_aff528.cpp"
int Q0(int x){return ((wt(x)+1)/2-1)&1;}
int L(int x){return x&1&(1^(x>>1)^(x>>2));}
int Bzero(int x){int m=((wt(x)+1)/2-1)&3;return m==0||m==3;}
int a(int x,int mask){return __builtin_parity(x&mask)^(mask>>10);}
void process(int mask,int u,int lo){
 auto d=basis<1024>(); Scan<16> scan;
 for(int i=0;i<1024;i++){
  int x=d[i],h=L(x),R=Q0(x)^h^(u==528);
  int b=Bzero(x)^(h&(Q0(x)^a(x,mask)));
  scan.A[i]=(1-R)*(1-2*b);
  scan.Y[i]=R*(1-2*b);
 }
 int cap=(152*528+63232-112*560-16*256-96*u-lo*192-1024)/224;
 int count=0,late=0,best=-999999;map<int,int>hist;
 scan.run(max(110,cap),[&](int z,auto g){
  count++;hist[z]++;
  for(int msk=0;msk<2048;msk++){
    int n=0,m=0;Wide W;
    if(z*224+16*512+lo*192+1024>152*528+63232-112*560-96*u&&(msk&1022)!=6&&(msk&1022)!=0)continue;
    for(int j=0;j<1024;j++){
     int x=d[j],M=L(x)^a(x,msk);
     n+=M^int(scan.Y[j]!=0);m+=M;
     W[j]=(1-M)*scan.Y[j]*g[j];
    }
    int room=152*n+63232-112*560-16*m-96*u-z*224-lo*192;
    if(room<1024)continue;
    int de=32*(n+u-m);wh(W);for(int v:W)de-=4*max(0,abs(v)-16);
    assert(de>=1024);
    best=max(best,room-de);
    if(room>=de){
     late++;
     assert(z==66 && u==496 && n==528 && (mask==0||mask==2));
    }
  }
 });
 cout<<mask<<" "<<u<<" "<<lo<<" cap "<<max(cap,110)<<" total "<<count<<" late "<<late<<" gap "<<(best==-999999?0:best)<<" hist";for(auto [x,y]:hist)cout<<" "<<x<<":"<<y;cout<<endl;
}
void light(int n,int mask,int bit){
 auto d=basis<1024>();Scan<16>S;
 int u=0,z=0;
 for(int i=0;i<1024;i++){
  int x=d[i],T=Q0(x)^(n==528),M=L(x)^a(x,mask)^bit;
  u+=T^M;z+=M;
  S.A[i]=(1-M)*(1-T)*(1-2*Bzero(x));S.Y[i]=(1-M)*T*(1-2*Bzero(x));
 }
 assert(z==256);
 int budget=152*n+63232-112*560-16*z-96*u-40*192;
 int cap=(budget-224*4-1024)/224;
 int count=0,best=1<<28;
 S.run(cap,[&](int h,auto g){
  count++;
  Wide W;int delta=0;
  for(int i=0;i<1024;i++){W[i]=g[i]*S.Y[i];delta+=64*abs(W[i]);}
  wh(W);
  for(int a:W)delta-=4*max(0,abs(a)-16);
  int cost=224*(h+4)+delta;
  best=min(best,cost);assert(cost>budget);
 });
 cout<<"light "<<n<<" "<<mask<<" "<<u<<" "<<cap<<" "<<count<<" "<<budget<<" "<<(count?best:-1)<<endl;
}
int main(){
 int p=0;for(int i=1;i<64;i++)if(wt(i)==2){for(int x=0;x<64;x++)f[x]|=((i&x)==i)<<p;p++;}
 for(int n:{496,528})for(int mask:{0,1,6,7})light(n,mask,mask==6);
 for(int u:{496,528})for(int r=0;r<=7;r++)for(int b:{0,2}){
  int mask=8*((1<<r)-1)+b;
  process(mask,u,mask<=2?8:24);
 }
}
