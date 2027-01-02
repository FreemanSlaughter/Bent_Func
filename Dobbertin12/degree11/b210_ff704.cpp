// Five-bit fibre bounds for b210. See b210_ff704.md.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using U = __uint128_t;
int pc(int n){return __builtin_popcount(n);}
struct Row {
    // 240 coefficient bits and one right-hand side, at most.
    U a=0,b=0;
    void flip(int j){
        if(j>=128)b^=U(1)<<(j-128);
        else a^=U(1)<<j;
    }
    int lead() const {
        if(a)return uint64_t(a)?__builtin_ctzll(a):64+__builtin_ctzll(a>>64);
        if(b)return uint64_t(b)?128+__builtin_ctzll(b):192+__builtin_ctzll(b>>64);
        return 256;
    }
    void add(Row x){a^=x.a;b^=x.b;}
};
#include <set>
using Mask=uint64_t;
Mask bit(int x){return Mask(1)<<x;}
int first(Mask x){return __builtin_ctzll(x);}
int sizeOf(Mask x){return __builtin_popcountll(x);}
int f[64];
Mask zeroMask;
int cost(Mask m){return sizeOf(m)+sizeOf(m&zeroMask);}
set<Mask> flats(int n,int dim){
    set<Mask> out;
    const int N=1<<n;
    vector<Mask> h(N);
    for(int a=1;a<N;a++)for(int x=0;x<N;x++)if(!__builtin_parity(a&x))h[a]|=bit(x);
    for(int a=1;a<N;a++)if(dim==n-1)out.insert(h[a]);
    else for(int b=a+1;b<N;b++)out.insert(h[a]&h[b]);
    return out;
}
Mask shift(Mask s,int x){
    Mask t=0;
    while(s){t|=bit(first(s)^x);s&=s-1;}
    return t;
}
set<Mask> affine(int dim){
    set<Mask> out;
    for(Mask s:flats(6,dim)){
        Mask seen=0;
        while(~seen){
            Mask a=shift(s,first(~seen));
            out.insert(a);seen|=a;
        }
    }
    return out;
}
vector<Mask> planes;
void cubic(){
    vector<Mask> exposed;
    for(Mask sub:flats(5,3)){
        Mask m=0;
        for(int x=0;x<64;x++)
            if(!f[x]||!(sub&bit(f[x])))m|=bit(x);
        exposed.push_back(m);
    }
    assert(exposed.size()==155);
    for(int dim:{4,5}){
        int bound=100;
        for(Mask s:affine(dim)){
            if(sizeOf(zeroMask&~s)>=12)continue;
            vector<int> minima(planes.size()+1);
            Mask dir=shift(s,first(s)),rest=~s;
            while(rest){
                Mask v=shift(dir,first(rest));
                rest&=~v;
                for(unsigned k=0;k<minima.size();k++){
                    int best=100;
                    for(Mask m:exposed)best=min(best,cost(m&v&~(k?planes[k-1]:Mask(0))));
                    minima[k]+=best;
                }
            }
            int a=minima[0];
            for(unsigned i=1;i<minima.size();i++)a=max(a,minima[i]+8);
            bound=min(bound,a);
        }
        cout<<"dimension "<<dim<<", lower bound on b/2 is "<<bound<<endl;
        assert(bound>=24);
    }
}
vector<Row> equations[64];
Row base[256];
int piv[256],n,order[64];
uint64_t nodes;
bool possible(int depth,Mask mask){
    nodes++;
    if(depth==64)return true;
    int saved=n,x=order[depth];
    bool ok=true;
    for(Row v:equations[x]){
        int a;
        while((a=v.lead())!=256){
            if(a==220){ok=false;break;}
            if(base[a].lead()!=256)v.add(base[a]);
            else{base[a]=v;piv[n++]=a;break;}
        }
        if(!ok)break;
    }
    if(ok&&possible(depth+1,mask))return true;
    while(n>saved)base[piv[--n]]=Row{};
    mask|=bit(x);
    int total=cost(mask);
    if(total>11)return false;
    int deficit=0;
    for(Mask h:planes){
        int p=cost(mask&h);
        if(total-p>7)return false;
        deficit+=max(0,4-p);
    }
    if(deficit>3*(11-total))return false;
    return possible(depth+1,mask);
}
void quadratic(){
    vector<int>A,B;
    for(int i=0;i<32;i++)if(pc(i)==2)A.push_back(i);
    for(int i=0;i<64;i++)if(pc(i)<=2)B.push_back(i);
    assert(A.size()*B.size()==220);
    for(int x=0;x<64;x++){
        for(int j=0;j<32;j++)if(pc(j)==2+bool(f[x])){
            Row q;
            for(unsigned a=0;a<A.size();a++)if((!f[x]&&A[a]==j)||
                (f[x]&&(j&A[a])==A[a]&&((j^A[a])&f[x]))){
                for(unsigned b=0;b<B.size();b++)if((x&B[b])==B[b])
                    q.flip(a*B.size()+b);
                if((A[a]&f[x])==A[a])q.flip(220);
            }
            equations[x].push_back(q);
        }
    }
    Mask twice=0,once=0;
    for(Mask h:planes){
        twice|=once&h;
        once|=h;
    }
    iota(order,order+64,0);
    stable_sort(order,order+64,[&](int a,int b){
        return make_pair(bool(bit(a)&twice),bool(f[a]))<
               make_pair(bool(bit(b)&twice),bool(f[b]));
    });
    assert(!possible(0,0));
    cout<<"degree 2, 220 coefficients, budget 11, "<<nodes<<" nodes, no solution\n";
}
int expand(int a,int mask){
    int out=0;
    while(mask){
        if(a&1)out|=mask&-mask;
        mask&=mask-1;a>>=1;
    }
    return out;
}
int main(){
    string line;
    for(int j=0;j<=210;j++)assert(getline(cin,line));
    istringstream row(line);
    int d;row>>d;assert(d==11);
    int t[2048]={};
    for(int m;row>>m;){
        assert(0<=m&&m<2048&&pc(m)<=3&&pc(m&428)<=1);
        for(int v=0;v<2048;v++)t[v]^=(v&m)==m;
    }
    for(int x=0;x<64;x++){
        int a=expand(x,2047^428);
        for(int i=0;i<5;i++)
            f[x]|=(t[a|expand(1<<i,428)]^t[a])<<i;
        if(!f[x]){assert(!t[a]);zeroMask|=bit(x);}
        for(int y=0;y<32;y++)
            assert(t[a|expand(y,428)]==(t[a]^__builtin_parity(y&f[x])));
    }
    assert(sizeOf(zeroMask)==20);
    int hits=0;
    for(Mask h:flats(5,4)){
        int u=0;
        for(int v:f)u+=(v!=0&&bool(h&bit(v)));
        hits=max(hits,u);
    }
    assert(hits==28);
    for(Mask h:affine(4))if(sizeOf(h&~zeroMask)==4)planes.push_back(h);
    assert(planes.size()==4);
    for(int x=0;x<64;x++){
        int u=0;
        for(Mask h:planes)u+=bool(h&bit(x));
        assert(u<=3);
        assert(!f[x]||u<=1);
    }
    cout<<"b210, 20 full fibres, at most 28 nonzero labels in a four-space, 4 minimum sections"<<endl;
    cubic();
    quadratic();
}
