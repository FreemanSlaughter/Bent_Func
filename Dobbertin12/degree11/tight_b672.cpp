#include "small_b672.cpp"
// All eight ranks are six.  Improve the charge at a=24,28,30, for e<624.
static int rad(int p){
 int r[8]={},a=0;
 for(int i=0,t=0;i<8;i++)for(int j=0;j<i;j++,t++)if(p>>t&1)
    r[i]|=1<<j,r[j]|=1<<i;
 for(int z=1;z<256;z++){
    int s=0;for(int t=z;t;t&=t-1)s^=r[__builtin_ctz(t)];
    if(!s){
        if(a)return (a<<8)|z;
        a=z;
    }
 }
 assert(false);return 0;
}
static const vector<L>& inside(int R){
 static map<int,vector<L>> mem;
 auto &out=mem[R]; if(out.size())return out;
 int a=R>>8,b=R&255;
 for(int i=0;i<volrows.size();i++){
    bool ok=true;for(int v:volrows[i])if(__builtin_parity(v&a)||__builtin_parity(v&b)){ok=false;break;}
    if(ok)out.push_back(vols[i]);
 }
 assert(out.size()==651);
 return out;
}
extern "C" int tighten(int*p){
 L g[8];int R[8],freq[256]={},m=0,shared=0;
 for(int i=0;i<8;i++){
    assert(half(p[i])==3);
    int r=R[i]=rad(p[i]),a=r>>8,b=r&255;
    for(int h:{a,b,a^b})shared=max(shared,++freq[h]);
    g[i]=divsq(p[i]);
 }
 for(int r:R)m=max(m,int(count(R,R+8,r)));
 int b28=3*(224-4*shared);
 int best=3*(224-4*m); // no 16, also covers at most m labels of weight 24
 best=min(best,624);
 for(int i=0;i<8;i++){
    int k=count(R,R+8,R[i]);
    if(3*(224-12*k)>=best)continue;
    bool first=true;
    for(int j=0;j<i;j++)if(g[j]==g[i])first=false;
    if(!first)continue;
    for(L v:inside(R[i])){
       L K=g[i]^v;
       int low=0;
       for(int j=0;j<8;j++)if(R[i]==R[j]&&findvol(K^g[j])>=0)low++;
       if(3*(28*(8-k)+24*k-8*low)>=best)continue;
       if(wt(K)!=24)continue;
       int acc=0;
       for(int j=0;j<8;j++)
          acc+=max(R[i]==R[j]?16:28,wt(K^g[j]));
       best=min(best,3*acc);
    }
 }
 return best*1000+b28;
}
