// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Independent checks of the signed-slice equations and balance filter.
// Compile with g++ -O3 -march=native -std=c++20 audit_filters.cpp -o audit_filters
// Run once per generated family input, e.g. ./audit_filters < 0.in
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "balance.hpp"
#include "weight3.hpp"
#include "quad12.hpp"
using U=uint32_t;
using W=uint64_t;
using Mask=__uint128_t;
static U bit(int i){return U(1)<<i;}
static U draw(){
    static U state=0x40d17beU;
    state ^= state<<13;
    state ^= state>>17;
    state ^= state<<5;
    return state;
}
static int rank(std::vector<U> t){
    int r=0;
    for(int j=31;j>=0;--j){
        int i=r;
        while(i<int(t.size()) && !(t[i]&bit(j)))++i;
        if(i==int(t.size()))continue;
        std::swap(t[i],t[r]);
        for(i=r+1;i<int(t.size());i++)if(t[i]&bit(j))t[i]^=t[r];
        ++r;
    }
    return r;
}
static int weight(Mask x){
    return __builtin_popcountll(W(x))+__builtin_popcountll(W(x>>64));
}
static Mask e[61][19],fixed[19];
static int choices[10][19];
static int nsigned=0,nbalance=0,nsimd=0;
// Rebuild the local four-dimensional image by listing all possible
// changes, then use all linear forms constant on the acceptable set.
static void signed_check(const int *target){
    ++nsigned;
    U values[32]={},rhs=0;
    int width=16;
    bool ok=weight3::add_constraints(values,rhs,width,target);
    std::vector<U> rows;
    for(int j:{3,5,6,8,9}){
        std::vector<Mask> span={0};
        U cols[30];
        for(int k=0;k<30;k++){
            Mask v=e[k+26][j];
            int size=int(span.size());
            auto place=std::find(span.begin(),span.end(),v);
            cols[k]=U(place-span.begin());
            if(place==span.end())for(int i=0;i<size;i++)span.push_back(v^span[i]);
        }
        assert(span.size()==16);
        for(int i=56;i<=60;i++)assert(!e[i][j]);
        std::vector<int> accepted;
        for(int i=0;i<16;i++){
            int y=128-2*weight(fixed[j]^span[i]);
            for(int h=0;h<4;h++)if(y==16*h-24 && (target[j]&bit(h)))accepted.push_back(i);
        }
        if(accepted.empty()){assert(!ok);return;}
        for(U a=1;a<16;a++){
            int v=__builtin_parity(a&accepted[0]);
            bool common=true;
            for(U b:accepted)if(__builtin_parity(a&b)!=v)common=false;
            if(common){
                U r=U(v)<<30;
                for(int i=0;i<30;i++)r|=U(__builtin_parity(a&cols[i]))<<i;
                rows.push_back(r);
            }
        }
    }
    assert(ok);
    std::vector<U> got;
    for(int j=16;j<width;j++){
        U r=U(!!(rhs&bit(j)))<<30;
        for(int i=0;i<30;i++)if(values[i]&bit(j))r|=bit(i);
        got.push_back(r);
    }
    int a=rank(rows),b=rank(got);
    rows.insert(rows.end(),got.begin(),got.end());
    assert(rank(rows)==a && (width==32 || a==b));
}
// The terms at z=0 and z=127 cancel. Every other cyclic orbit has size
// seven. Sum each representative directly by comparing complementary t.
static bool direct_balance(U y){
    int sum=0;
    for(int j=0;j<18;j++){
        Mask v=fixed[j];
        for(int i=0;i<30;i++)if(y&bit(i))v^=e[26+i][j];
        for(int i=0;i<64;i++)sum+=((v>>i)^(v>>(127-i)))&1?-1:1;
    }
    return sum==0;
}
static U lift(U off,const U *dirs,U code){
    for(int j=0;code;code>>=1,j++)if(code&1)off^=dirs[j];
    return off;
}
// Check that the masked Gray code visits exactly the prescribed zeros.
static void scan(int n){
    U q[32][32]={},l[32];
    for(int j=0;j<n;j++){
        l[j]=draw()&255;
        for(int i=0;i<j;i++)q[j][i]=q[i][j]=draw()&255;
    }
    U c=draw()&255;
    std::vector<U> hits;
    auto save=[&](U v){hits.push_back(v);};
    speed48::solve<4>(n,c,l,q,save);
    std::sort(hits.begin(),hits.end());
    size_t cursor=0;
    for(U v=0;v<bit(n);v++){
        if(!balance::good[(v>>9)>>balance::skip])continue;
        U value=c;
        for(int i=0;i<n;i++)if(v&bit(i)){
            value^=l[i];
            for(int j=0;j<i;j++)if(v&bit(j))value^=q[i][j];
        }
        if(!value)assert(cursor<hits.size() && hits[cursor++]==v);
    }
    assert(cursor==hits.size());
    ++nsimd;
}
static void balance_check(int n){
    U sol[32]={},off=draw()&(bit(30)-1);
    for(int i=0;i<n;i++)sol[i]=bit(i)|((draw()&(bit(30)-1))&~(bit(n)-1));
    std::vector<U> basis(sol,sol+n);
    balance::measure(fixed);
    bool any=balance::split(off,sol,n);
    assert(rank({sol,sol+n})==n);
    basis.insert(basis.end(),sol,sol+n);
    assert(rank(basis)==n);
    int k=balance::skip==31?n:balance::skip+9;
    bool found=false;
    for(int j=0;j<(1<<(n-k));j++){
        bool good=balance::good[j];
        if(good)found=true;
        for(int i=0;i<4;i++){
            U code=(U(j)<<k)|(draw()&(bit(k)-1));
            bool exact=direct_balance(lift(off,sol,code));
            if(balance::skip==31)assert(good);
            else assert(exact==good);
            ++nbalance;
        }
    }
    assert(found==any);
    if(n==15 && any && nsimd<3)scan(n);
}
int main(){
    int q,c,d,m;
    assert(scanf("%d%d%d%d",&q,&c,&d,&m)==4);
    assert(m>0 && m<=10);
    for(int i=0;i<m;i++){
        int x,y;
        assert(scanf("%d%d",&x,&y)==2);
        for(int &v:choices[i])assert(scanf("%d",&v)==1);
    }
    for(auto &r:e)for(auto &v:r){
        W a,b;
        assert(scanf("%lu%lu",&a,&b)==2);
        v=a|(Mask(b)<<64);
    }
    weight3::custom_init(e);
    balance::init(e);
    U at=0;
    for(int rep=0;rep<100;rep++){
        U a=draw()&(bit(25)-1);
        for(int i=0;i<25;i++)if((a^at)&bit(i))weight3::step(i);
        at=a;
        for(int j=0;j<19;j++){
            fixed[j]=e[0][j];
            for(int i=0;i<25;i++)if(a&bit(i))fixed[j]^=e[1+i][j];
        }
        for(int i=0;i<m;i++)signed_check(choices[i]);
        balance_check(rep%2?15:16+int(draw()%8));
    }
    assert(nsimd);
    printf("Q=%d C=%d D=%d  signed %d  balance %d  Gray scans %d\n",q,c,d,nsigned,nbalance,nsimd);
}
