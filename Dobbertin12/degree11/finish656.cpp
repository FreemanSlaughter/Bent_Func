// See finish656.md. Reuse the divided square, exterior ranks and RREF volumes.
#include "joint656hi.cpp"
// Rank-pair weight floor from the five possible small tops.
static int wt(L x){
 if(!x)return 0;
 int r=rankscore(x),u=r>>5,v=r&31;
 if(u==4&&v==6)return 16;
 if(u==6&&v==10)return 24;
 if((u==6&&v==14)||(u==7&&v==12))return 28;
 if(u==8&&v==12)return 30;
 return max(32,wfl[u][v]);
}
// Minimum over the nonempty set of h-dependent sections.
static int muBound(int *W,int mu){
 if(!mu)return accumulate(W,W+8,0);
 int best=999;
 for(int mask=1;mask<256;mask++){
   int a=0,b=0;
   for(int i=0;i<8;i++){
    if(mask>>i&1)a+=max(32,W[i]);else b+=W[i];
   }
   best=min(best,b+max(mu,a));
 }
 return best;
}
// Output order: zero section, H nonzero with a 16, H nonzero without a 16,
// then H zero without a zero section. Each entry bounds the total cost.
extern "C" void quick(int *p,int mu,int *out){
  int h[8];L g[8];for(int i=0;i<8;i++)h[i]=half(p[i]),g[i]=divsq(p[i]);
  int zcost=9000,one=9000,freeK=9000;
  int maxs=0, maxn=0;
  int forb[8]={},forb2[8]={};
  for(int i=0;i<8;i++){
   int w[8],e=0,simple=0;
   for(int j=0;j<8;j++){
    L v=g[i]^g[j];int d=wt(v);
    w[j]=d;
    int r=rankscore(v),u=r>>5,b=r&31;
    e+=costw[h[j]][d];
    if(u>7)forb[i]|=1<<j;
    if(b>12)forb2[i]|=1<<j;
    simple+=(!d||d==16) ? 16 : (u<=6&&b<=14) ? 24 : b<=12 ? 28 : 32;
   }
   one=min(one,simple);
   zcost=min(zcost,max(e,3*muBound(w,mu)));
  }
  for(int k=1;k<256;k++){
   bool ok=true;bool ok2=true;
   for(int t=k;t;t&=t-1){
    int i=__builtin_ctz(t);
    if(k&forb[i])ok=false;
    if(k&forb2[i])ok2=false;
   }
   int num=__builtin_popcount(k);
   if(ok) maxn=max(maxn,num);
   if(ok2)maxs=max(maxs,num);
  }
  for(int i=0;i<=maxs;i++){
    int w[8];for(int j=0;j<8;j++)w[j]=j<i?16:24;
    freeK=min(freeK,muBound(w,mu));
  }
  out[0]=zcost;out[1]=3*one;out[2]=3*(maxn*24+(8-maxn)*28);out[3]=3*freeK;
}
// Stationary case.  The coordinate h is a common radical direction.
extern "C" int stationary(int *p,int mu,int h,int cap,int *num){
 L g[8];for(int i=0;i<8;i++)g[i]=divsq(p[i]);
 int best=1000;  // only the comparison with cap is used
 auto test=[&](L K){
   int q=0,t=0,a[8],b[8];
   for(int i=0;i<8;i++){
     int w=wt(K^g[i]);a[i]=w;
     b[i]=w<=24?32:max(w,40);
     q+=w;
     if(3*q>cap)return;
   }
   for(int mask=1;mask<256;mask++){
    int c=0,v=0;
    for(int j=0;j<8;j++)if(mask>>j&1)c+=b[j];else v+=a[j];
    best=min(best,3*(max(c,mu)+v));
   }
 };
 for(int i=0;i<8;i++)test(g[i]);
 int need=0;
 for(int l=0;l<=8;l++){
  int w[8];for(int j=0;j<8;j++)w[j]=j<l?16:24;
  if(3*muBound(w,mu)<=cap){need=l;break;}
 }
 *num=need;
 if(best<=cap)return best;
 if(!need)return 0;
 static map<int,vector<L>> hv;
 if(!hv.count(h)){
  auto &a=hv[h];
  for(int i=0;i<vols.size();i++){
   bool valid=1;
   for(int j:volrows[i])if(__builtin_parity(j&h))valid=0;
   if(valid)a.push_back(vols[i]);
  }
  assert(a.size()==11811);
 }
 auto &a=hv[h];
 for(int i=0;i<=8-need;i++){
  bool prior=false;
  for(int j=0;j<i;j++)if(g[i]==g[j])prior=true;
  if(prior)continue;
  vector<L>D; int init=0;
  for(int j=i;j<8;j++){
   if(g[i]==g[j])init++;
   else if((rankscore(g[i]^g[j])&31)<=12)D.push_back(g[i]^g[j]);
  }
  if(int(D.size())+init<need)continue;
  for(L v:a){
   int good=init;
   for(L d:D)if(findvol(v^d)>=0)good++;
   if(good<need)continue;
   test(v^g[i]);
   if(best<=cap)return best;
  }
 }
 return max(best,cap+1);
}

// When cap < 8*24*3, at least one section vanishes or is a four-flat.
// Try each possible fourth part directly, without any slope condition.
extern "C" int small_cap(int *p, int cap){
    assert(cap < 576);
    L g[8];
    for(int i=0;i<8;i++) g[i]=divsq(p[i]);
    auto passes=[&](L K){
        int total=0;
        for(int j=0;j<8;j++){
            total+=costw[half(p[j])][wt(K^g[j])];
            if(total>cap) return false;
        }
        return true;
    };
    for(L f:g){
        if(passes(f)) return 0;
        for(L v:vols) if(passes(f^v)) return 0;
    }
    return 1;
}
