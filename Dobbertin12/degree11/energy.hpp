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
using GramRows=array<L,36>;
GramRows current;
int base;

int n;
using Big=__uint128_t;
struct Col{ Big v[10]={}; };
Col initial,change[36];
int wmin;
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
void setup(int id){
    string l;
    ifstream file("aux");
    int k;
    for(int j=0;j<=id;j++)getline(file,l);
    istringstream dat(l);
    dat>>k>>wmin;
    assert(k==id);
    first.fill(1);second=first;
    int m;
    dat>>m;
    for(int i=0;i<m;i++){
        int v;dat>>v;
        if(v<256)mul(first,sign(v));
        mul(second,sign(v&255));
    }
    for(int j=-1;j<36;j++)for(int i=0;i<10;i++){
        L a,b;dat>>a>>b;
        (j<0?initial:change[j]).v[i]=a|(Big(b)<<64);
    }
    assert(dat);
}
int vals[512],f[512];
void transform9(int *v){
  for(int d=1;d<512;d*=2)
    for(int i=0;i<512;i+=2*d)for(int j=i;j<i+d;j++){
        int a=v[j],b=v[j+d];
        v[j]=a+b;v[j+d]=a-b;
    }
}
struct Cost {int w,p,e,r,extra;};
Cost test(L q,int r){
    Col b=initial;
    for(L x=q;x;x&=x-1){
        auto &g=change[__builtin_ctzll(x)];
        for(int i=0;i<10;i++)b.v[i]^=g.v[i];
    }
    int p=r+max(base,2*dim(b));

    Block a=first,c=second;
    for(L x=q;x;x&=x-1){
        int j=__builtin_ctzll(x);
        if(qv[j]<256)mul(a,rows[j]);
        mul(c,rows[j]);
    }
    transform<128>(a);transform<128>(c);
    int peak=0;
    for(int j=0;j<256;j++)peak=max(peak,abs(a[j])+abs(c[j]));
    int lb=max(224*p,192*p+4*(18*peak-1024));

    int histo[513]={};
    for(int j=0;j<256;j++){
        histo[abs(a[j]+c[j])]++;
        histo[abs(a[j]-c[j])]++;
    }
    int rounds[5]={};
    for(int j=0;j<=peak;j+=8)if(histo[j]){
        for(int k=0;k<5;k++){
            int t=(16+k)*j;
            int dx=t-256*min(4,(t+128)/256);
            rounds[k]+=histo[j]*dx*dx;
        }
    }
    for(int k=0;k<5;k++){
        int v=16+k;
        int den=256*(v-2);
        lb=max(lb,(rounds[k]+512*(96*v*p-512*(v-18)*(v-18))+den-1)/den);
    }
    lb=(lb+127)/128*128;


    if(!base)lb=max(lb,3584);
    for(int i=0;i<256;i++){
        vals[i]=a[i]+c[i];vals[i+256]=a[i]-c[i];}
    copy(vals,vals+512,f);transform9(f);
    int extra=0;
    for(int i=0;i<512;i++)f[i]/=512;
    for(int k=64;k<=peak;k+=8)if(histo[k]){
        int G[512],tot=0;
        for(int i=0;i<512;i++){
            int x=vals[i];
            G[i]=abs(x)>=k?(x>0?1:-1):0;
            if(G[i])tot+=18*abs(x)-1024;
        }
        transform9(G);
        int b=1;for(int i=0;i<512;i++)b=max(b,G[i]*f[i]);
        extra=max(extra,(tot+b-1)/b);
    }
    lb=max(lb,192*p+4*extra);
    return {256-peak/2,p,(lb+127)/128*128,r,extra};
}
int rankto(int k){
    L b[36]={},m=(1ull<<k)-1;
    int r=0;
    for(int i=0;i<k;i++){
        L z=current[i]&m;
        while(z){
            int j=__builtin_ctzll(z);
            if(!b[j]){b[j]=z;r++;break;}
            z^=b[j];
        }
    }return r;
}
struct Data{
    int id;
    GramRows t[36]={},g;
    Data(int id):id(id){
        int ix=0;
        for(int j=0;j<512;j++)if(__builtin_popcount(j)==2){
            rows[ix]=sign(j&255);qv[ix++]=j;
        }
        setup(id);
        int k,r;
        ifstream mx("qm");
        string line;
        while(getline(mx,line)){
            istringstream in(line);
            int j;in>>j;if(j!=id)continue;
            in>>n>>k>>r>>base;
            int cols[36];
            for(int z=0;z<k;z++)in>>cols[z];
            for(int y=0;y<n;y++)in>>g[y];
            for(int z=0;z<k;z++)for(int y=0;y<n;y++)in>>t[cols[z]][y];
            assert(in);return;
        }
        abort();
    }
    Cost get(L q){
        current=g;
        for(L x=q;x;x&=x-1){
            int b=__builtin_ctzll(x);
            for(int y=0;y<n;y++)current[y]^=t[b][y];
        }
        return test(q,rankto(n));
    }
};
