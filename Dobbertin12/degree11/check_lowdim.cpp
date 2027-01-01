#include <bits/stdc++.h>
using namespace std;

using Block=array<short,256>;
template<int d>
inline __attribute__((always_inline)) void transform(Block &h){
    for(int i=0;i<256;i+=2*d)for(int j=0;j<d;j++){
        int x=h[i+j], y=h[i+d+j];
        h[i+j]=x+y;h[i+d+j]=x-y;
    }
    if constexpr(d>1)transform<d/2>(h);
}
Block sign(int v){
    Block b;
    for(int i=0;i<256;i++)b[i]=(i&v)==v?-1:1;
    return b;
}
void mul(Block &h,const Block &g){for(int i=0;i<256;i++)h[i]*=g[i];}
using L=uint64_t;
using Mat=array<L,36>;
Mat current;
int base;

int n;
using Big=__uint128_t;
struct Col{ Big v[10]={}; };
Col initial,change[36];
Block first,second;
Block rows[36];int qv[36];

Big det[10];
int dim(Col &b){
    int r=0;
    for(auto v:b.v){
        for(int j=0;j<r;j++)v=min(v,v^det[j]);
        if(v)det[r++]=v;
    }
    return r;
}
int d,id;
Mat M[37];
int rankto(int k){
  L b[36]={};
  int r=0;
  for(int i=0;i<k;i++){
    L z=current[i];
    while(z){
      int j=__builtin_ctzll(z);
      if(!b[j]){b[j]=z;r++;break;}
      z^=b[j];
    }
  }
  return r;
}
void test(L q,int g,int r,int key){
    current=M[36];
    Col v=initial;
    Block a=first,c=second;
    for(L x=q;x;x&=x-1){
        int j=__builtin_ctzll(x);
        if(qv[j]<256)mul(a,rows[j]);
        mul(c,rows[j]);
        for(int k=0;k<10;k++)v.v[k]^=change[j].v[k];
        for(int k=0;k<n;k++)current[k]^=M[j][k];
    }
    int p=rankto(n)+max(base,2*dim(v));
    Block f0=a,f1=c;
    transform<128>(a);transform<128>(c);
    int w[512],peak=0,l1=0;
    int histo[513]={};
    for(int j=0;j<256;j++){
        w[j]=a[j]+c[j]; w[j+256]=a[j]-c[j];
        histo[abs(w[j])]++;histo[abs(w[j+256])]++;
        peak=max(peak,abs(a[j])+abs(c[j]));l1+=abs(w[j])+abs(w[j+256]);
    }
    int lb=max(224*p,192*p+4*(18*peak-1024));
    int extra[5]={};
    for(int j=0;j<=peak;j+=8)if(histo[j]){
        for(int k=0;k<5;k++){
            int t=(16+k)*j;
            int dx=t-256*min(4,(t+128)/256);
            extra[k]+=histo[j]*dx*dx;
        }
    }
    for(int k=0;k<5;k++){
        int v=16+k;
        int den=256*(v-2);
        lb=max(lb,(extra[k]+512*(96*v*p-512*(v-18)*(v-18))+den-1)/den);
    }
    for(int t=64;t<=peak;t+=8)if(histo[t]){
        Block x={},y={};
        int earn=0;
        for(int j=0;j<512;j++)if(abs(w[j])>=t){
            (j<256?x:y)[j&255]=w[j]>0?1:-1;
            earn+=18*abs(w[j])-1024;
        }
        transform<128>(x);transform<128>(y);
        int maxx=0;
        for(int j=0;j<256;j++)maxx=max({maxx,f0[j]*(x[j]+y[j]),f1[j]*(x[j]-y[j])});
        lb=max(lb,192*p+(4*earn+maxx-1)/maxx);
    }
    lb=max(lb,192*p+4*(18*512-2*l1));
    lb=(lb+127)/128*128;
    cout<<id<<" "<<g<<" "<<r<<" "<<key<<" "<<q<<" "<<256-peak/2<<" "<<p<<" "<<lb<<" "<<l1<<"\n";
}
int main(){
 int ix=0;
 for(int j=0;j<512;j++)if(__builtin_popcount(j)==2)rows[ix]=sign(j&255),qv[ix++]=j;
 int m;
 while(cin>>id>>d>>n>>m){
    base=n==36?0:2*(37-n);
    first.fill(1);second=first;
    for(int i=0;i<m;i++){
        int v;cin>>v;
        if(v<256)mul(first,sign(v));
        mul(second,sign(v&255));
    }
    for(int j=-1;j<36;j++)for(int i=0;i<10;i++){
        L a,b;cin>>a>>b;
        (j<0?initial:change[j]).v[i]=a|(Big(b)<<64);
    }
    for(int j=-1;j<36;j++)for(int i=0;i<n;i++)cin>>M[j<0?36:j][i];
    int g,r;
    int counted=0;
    while(cin>>g>>r&&g>=0){
       int key=0;
       for(int j=0;j<r;j++){int u;cin>>u;key=(key<<8)|u;}
       L q;int k;cin>>q>>k;
       int cols[36];for(int j=0;j<k;j++)cin>>cols[j];
       for(int j=0;j<1<<k;j++){
         if(j)q^=L(1)<<cols[__builtin_ctz(j)];
         test(q,g,r,key); counted++;
       }
    }
    assert(g==-1 && counted==r && cin);
 }
}
