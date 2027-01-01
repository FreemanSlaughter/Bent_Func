#pragma once
// Integer Walsh bounds, see dswitch.md.
int dot(int x,int y){return __builtin_parity(x&y);}
long long fw(int *u){
 for(int s=1;s<1024;s*=2)for(int j=0;j<1024;j+=2*s)for(int k=j;k<j+s;k++){
 int a=u[k],b=u[k+s];u[k]=a+b;u[k+s]=a-b;
 }
 long long d=0;for(int i=0;i<1024;i++)d+=max(0,abs(u[i])-16);
 return d;
}
using Vec=array<int,1024>;
// In each iteration compute two exact lower bounds using feasible masks.
int dual(Vec Y,Vec gap,int threshold,int target) {
 const int cap=1500;
 int best=0,active=0;
 Vec w{},acc{};

 for(int i=0;i<1024;i++) if(Y[i]) {
   w[i]=Y[i]*cap;
   if(threshold)active+=16-gap[i];
 }
 for(int step=1;step<=300;step++){
   Vec a=w;
   fw(a.data());
   int value=active*cap;
   for(int i=0;i<1024;i++){
     value+=abs(w[i])*gap[i]-max(abs(a[i])-threshold*cap,0);
     a[i]=(a[i]>threshold*cap)-(a[i]<-threshold*cap);
     acc[i]+=w[i];
   }

   best=max(best,4*value/cap);
   if(best>target)return best;
   Vec avg=acc;
   fw(avg.data());
   long long b=1LL*step*active*cap;
   for(int i=0;i<1024;i++)b+=abs(acc[i])*gap[i]-max(abs(avg[i])-step*threshold*cap,0);
   best=max(best,int(4*b/(cap*step)));
   if(best>target)return best;
   fw(a.data());
   for(int i=0;i<1024;i++) if(Y[i]){
     int c=clamp(abs(w[i])+gap[i]-Y[i]*a[i],0,cap);
     w[i]=Y[i]*c;
   }
 }
 return best;
}
