// Pointwise tests on both X slices. Z uses its quadratic sign.
using Rv=array<double,2048>;
void had(Rv& v){
 for(int b=1;b<2048;b*=2)for(int a=0;a<2048;a+=b*2)for(int k=a;k<a+b;k++){
    double x=v[k],y=v[k+b];v[k]=x+y;v[k+b]=x-y;
 }
}
double prox(double a,int lo,int hi,double tau){
 return clamp(double(lo+hi),a+tau*lo,a+tau*hi);
}
long long minScalar=LLONG_MAX;
int trial(int t,int rounds){
 int res[2048],u[2048],v[2048];
 for(int i=0;i<2048;i++){
   int y=(i/64)%16,e=i%64;
   int l=ell[y],m=L[e]^l,q=m^Q[y];
   int f=g[e]^dot(e,sl[y])^((t>>y)&1)^(y==0)^(L[e]&Q[y])^S[e]^((i>>10)&m);
   res[i]=2*q+4*f;
   u[i]=res[i]-16-(res[i]==6?8:0);
   v[i]=res[i]+16-(res[i]>2?8:0);
 }
 Rv a{},p,b;
 const double tau=.25;
 for(int step=1;step<=rounds;step++){
    for(int i=0;i<2048;i++){
       p[i]=prox(a[i],u[i],v[i],tau);b[i]=2*p[i]-a[i];
    }
    constexpr int scale=8192;
    long long limit=1LL*scale*(1048576-2048*255+548*112+256+penalty*192);
    Vec even,odd;
    for(int i=0;i<2048;i++){
      int h=lround(p[i]*scale);assert(abs(h)<=500000);
      int x=u[i],y=v[i];
      assert(x>=-18&&y<=18&&x-8< -18&&y+8>18&&(x-res[i])%8==0&&(y-res[i])%8==0);
      limit-=max(x*(scale*x-h),y*(scale*y-h));
      if(i<1024)even[i]=odd[i]=h;
      else even[i-1024]+=h,odd[i-1024]-=h;
    }
    fw(even.data());fw(odd.data());
    limit*=2;
    for(int i=0;i<1024;i++)limit-=max(128*scale,abs(even[i]))+abs(odd[i]);
    if(limit>0){minScalar=min(minScalar,limit);return step;}
    had(b);
    for(int i=0;i<2048;i++){
       double s=abs(b[i]),h=i<1024?128:0;
       b[i]=copysign(max(min(s,h),s-1024*tau),b[i]);
    }
    had(b);
    for(int i=0;i<2048;i++)a[i]+=1.6*(b[i]/2048.-p[i]);
 }
 return 0;
}
