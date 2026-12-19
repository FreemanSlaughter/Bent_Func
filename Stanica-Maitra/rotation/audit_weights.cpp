// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Verify the cubic input equations by direct weights and interpolation.
// Use the input tables checked by audit_tables.py and audit_tables40.py.
// g++ -O3 -march=native -std=c++20 audit_weights.cpp -o audit_weights
// ./audit_weights 16 < work48/0.in   or  ./audit_weights 40 < work12/0.in
#include <array>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using W=uint64_t;
using V=__uint128_t;
int wt(V x){ return popcount(W(x))+popcount(W(x>>64)); }
int rot(int x){ return ((x<<1)&127)|(x>>6); }
int rep(int x){
    int a=x>>7,b=x&127,r=x;
    for(int i=0;i<7;i++,a=rot(a),b=rot(b))
        r=min({r,(a<<7)+b,(b<<7)+a});
    return r;
}
int Z[19],start_at[109];
V rows[61][19];
alignas(64) W table[61][2832];
int mag,q,c,d;
unordered_map<W,V> polys;
V term(W x){ auto i=polys.find(x);return i==polys.end()?0:i->second; }
V dom[108];
W img[108];
int rk;
void verify_linear_map(V x,W y){
    // Prove that every retained subspace test is a linear combination
    // of the 108 necessary weight parities. The combination may depend
    // on the projection but must work at every interpolation point.
    while(x){
        int j=W(x)?countr_zero(W(x)):64+countr_zero(W(x>>64));
        if(!dom[j]){ dom[j]=x;img[j]=y;rk++;return; }
        x^=dom[j];y^=img[j];
    }
    assert(!y);
}
unsigned spans[64],sz,omit;
void quotient(){
    // Include the unit at z=1, and all constant row flips from E.
    spans[0]=0;spans[1]=1;sz=2;
    for(int i=56;i<=60;i++){
        unsigned x=0;
        for(int j=0;j<19;j++){
            assert(rows[i][j]==0 || rows[i][j]==~V(0));
            if(rows[i][j] && popcount(unsigned(Z[j]))%2)x|=1u<<j;
        }
        for(unsigned k=0;k<sz;k++)spans[k+sz]=spans[k]^x;
        sz*=2;
    }
    sort(spans,spans+sz);
    sz=unique(spans,spans+sz)-spans;
    for(unsigned i=0;i<sz;i++)omit|=bit_floor(spans[i]);
}
unsigned project(unsigned m){
    unsigned best=m,y=0,b=1;
    for(unsigned i=0;i<sz;i++)best=min(best,m^spans[i]);
    for(int j=0;j<19;j++)if(!(omit>>j&1)){
        if(best>>j&1)y|=b;
        b<<=1;
    }
    return y;
}
void build(){
    int m=0;
    for(int z=1;z<128;z++)if(rep(z)==z)Z[m++]=z;
    assert(m==19);
    int n=0,k=0;
    vector<int> words;
    for(int a=0;a<16384;a++)if(popcount(unsigned(a))>=10 && rep(a)==a){
        start_at[n++]=k/64;
        for(int x=a;;x=(x-1)&a){
            words.push_back(x);k++;
            if(!x)break;
        }
    }
    assert(n==108 && k==181248);
    start_at[108]=k/64;
    for(int h=0;h<=60;h++){
        int full[16384]={};
        for(int j=0;j<19;j++)for(int u=0;u<128;u++){
            int t=u,z=Z[j];
            for(int l=0;l<7;l++,t=rot(t),z=rot(z))
                full[((t^z)<<7)+t]=int(rows[h][j]>>u&1);
        }
        // On z=0, only the fixed monomials in Q survive.
        if(!h)for(int t=0;t<128;t++)for(int j=0;j<3;j++)if(q>>j&1){
            int e=1|(2<<j);
            for(int l=0;l<7;l++,e=rot(e))full[(t<<7)+t]^=((t&e)==e);
        }
        for(int i=0;i<k;i++)table[h][i/64]|=W(full[words[i]])<<(i%64);
    }
}
alignas(64) W zeros[2832];
int tested;
void point(int a,int b,int c,V value){
    auto A=a?table[a]:zeros;
    auto B=b?table[b]:zeros;
    auto C=c?table[c]:zeros;
    V syndrome=0;
    for(int j=0;j<108;j++){
        int w=0;
        for(int i=start_at[j];i<start_at[j+1];i++)
            w+=popcount(table[0][i]^A[i]^B[i]^C[i]);
        assert(w%4==0);
        syndrome|=V(w/4%2)<<j;
    }
    unsigned s=0;
    for(int j=0;j<19;j++){
        V v=rows[0][j];
        if(a)v^=rows[a][j];
        if(b)v^=rows[b][j];
        if(c)v^=rows[c][j];
        int m=128-2*wt(v);
        if(mag==16){
            assert(m%16==0);
            if(j>0 && j<18 && m/16%2)s|=1u<<(j-1);
        }else{
            int t=m-8*(popcount(unsigned(Z[j]))%2);
            assert(t%16==0);
            if(t/16%2)s|=1u<<j;
        }
    }
    W u=W(value>>64),v=uint32_t(value);
    if(mag==16){
        assert(s==(u&131071));
        v|=(u>>17)<<32;
    }else assert(project(s)==u);
    verify_linear_map(syndrome,v);
    tested++;
}
int main(int argc,char** argv){
    assert(argc==2);mag=stoi(argv[1]);assert(mag==16||mag==40);
    int nt;cin>>q>>c>>d>>nt;
    for(int i=0,k;i<(mag==16?2:21)*nt;i++)cin>>k;
    for(auto &r:rows)for(auto &x:r){
        W a,b;cin>>a>>b;x=V(b)<<64|a;
    }
    int n;cin>>n;
    for(int i=0;i<n;i++){
        W k,u,v;cin>>k>>u>>v;
        assert(k<(W(1)<<60) && popcount(k)<=3 && !polys.count(k));
        polys[k]=V(u)<<64|uint32_t(v);
    }
    assert(cin);
    build();quotient();
    auto k=[](int i){return W(1)<<(i-1);};
    V v0=term(0);
    point(0,0,0,v0);
    for(int a=1;a<=60;a++){
        V v1=v0^term(k(a));
        point(a,0,0,v1);
        for(int b=1;b<a;b++){
            V v2=v1^term(k(b))^term(k(a)|k(b));
            point(a,b,0,v2);
            for(int e=1;e<b;e++)
                point(a,b,e,v2^term(k(e))^term(k(a)|k(e))^term(k(b)|k(e))^term(k(a)|k(b)|k(e)));
        }
    }
    assert(tested==36051);
    cout<<mag<<" "<<q<<" "<<c<<" "<<d<<" "<<tested<<" "<<rk<<"\n";
}
