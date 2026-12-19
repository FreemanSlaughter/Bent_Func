// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Independent scalar checks for the SIMD routines used by family48.cpp.
// Compile with g++ -O3 -march=native -std=c++20 audit_kernels.cpp -o audit_kernels
// and run ./audit_kernels with assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "linear48.hpp"
#include "matrix48.hpp"
#include "quad48.hpp"
using U=uint32_t;
using V=__m512i;
static U draw(){
    static U state=0x48d17beU;
    state ^= state<<13;
    state ^= state>>17;
    state ^= state<<5;
    return state;
}
static U bit(int j){return U(1)<<j;}
static U first(int n){return n==32?~U(0):bit(n)-1;}
static U inner(const U *cols,U s){
    U out=0;
    for(int j=0;s;s>>=1,++j)if(s&1)out^=cols[j];
    return out;
}
// Scalar rank of a binary matrix, represented by a list of column vectors.
static int rank(const U *cols,int n){
    U t[32]={};
    std::copy(cols,cols+n,t);
    int r=0;
    for(int j=31;j>=0;--j){
        int i=r;
        while(i<n && !(t[i]&bit(j)))++i;
        if(i==n)continue;
        std::swap(t[i],t[r]);
        for(i=r+1;i<n;++i)if(t[i]&bit(j))t[i]^=t[r];
        ++r;
    }
    return r;
}
static void linear(){
    int cases=0,bad=0;
    for(int n=1;n<=31;++n)for(int m=1;m<=32;++m)
    for(int rep=0;rep<8;++rep){
        U t[32],kernel[32]={},solution=0;
        for(int j=0;j<32;++j)t[j]=draw()&first(m);
        if(rep==0 || rep==1)std::fill_n(t,n,0);
        if(rep==2 || rep==3)for(int i=1;i<n;i++)t[i]=t[0];
        U rhs=(rep&1)?draw()&first(m):inner(t,draw()&first(n));
        t[n]=rhs;
        int d=speed48::linear(n,m,t,rhs,kernel,solution);
        int r=rank(t,n);
        assert((d<0)==(rank(t,n+1)>r));
        ++cases;
        if(d<0){++bad;continue;}
        assert(d==n-r && rank(kernel,d)==d);
        assert(!(solution>>n) && inner(t,solution)==rhs);
        for(int i=0;i<d;i++)assert(!(kernel[i]>>n) && inner(t,kernel[i])==0);
    }
    std::printf("Linear systems %d, inconsistent %d\n",cases,bad);
}
static U eval(int n,U c,const U *l,const U a[][32],U x){
    U y=c;
    for(int i=0;i<n;i++)if(x&bit(i)){
        y^=l[i];
        for(int j=0;j<i;j++)if(x&bit(j))y^=a[j][i];
    }
    return y;
}
static void matrix(){
    int cases=0;
    for(int n=0;n<=30;n++)for(int rep=0;rep<32;rep++){
        // Basis vectors can be dependent here. Pullback must work for
        // every affine map, regardless of rank.
        U a[32][32],l[32],c=draw(),basis[32];
        for(int i=0;i<32;i++){
            for(U &v:a[i])v=draw();
            l[i]=draw();
            basis[i]=draw()&first(30);
            if(rep==0)basis[i]=0;
            if(rep==1)basis[i]=i<30?bit(i):0;
        }
        speed48::Matrix m;
        m.init(a);
        U q[32][32]={};
        // A projection different from those used by the search.
        U mask=rep%2?draw():~U(0);
        auto map=[&](V x){return _mm512_set1_epi32(mask)&x;};
        U z=m.apply(basis,n+1,l,c,q,map)&mask;
        auto F=[&](U y){return eval(30,c,l,a,basis[n]^inner(basis,y))&mask;};
        assert(F(0)==z);
        for(int j=0;j<n;j++){
            assert(F(bit(j))==(z^q[31][j]));
            for(int k=0;k<j;k++){
                assert(q[j][k]==q[k][j]);
                assert(F(bit(j)|bit(k))==(z^q[31][j]^q[31][k]^q[j][k]));
            }
        }
        ++cases;
    }
    std::printf("Quadratic pullbacks %d, free dimensions 0 through 30\n",cases);
}
static void gray(){
    uint64_t points=0,hits=0;
    for(int n=9;n<=19;n++)for(int rep=0;rep<3;rep++){
        U q[32][32]={},l[32]={};
        // Dense, many-solution, and diagonal linear tests.
        for(int i=0;i<n;i++){
            U m=rep==1?0xffff003fu:~U(0);
            l[i]=rep==2?(bit(i)&65535):(draw()&m);
            for(int j=0;j<i;j++)q[i][j]=q[j][i]=rep==2?0:draw()&m;
        }
        U x=draw()&first(n),c=eval(n,0,l,q,x)^0xaf630000u;
        std::vector<U> got;
        auto record=[&](U y){got.push_back(y);};
        speed48::solve<4>(n,c,l,q,record);
        std::sort(got.begin(),got.end());
        size_t k=0;
        for(U i=0;i<bit(n);++i){
            ++points;
            if((eval(n,c,l,q,i)&65535)==0){
                assert(k<got.size() && got[k]==i);
                ++k;
            }
        }
        assert(k==got.size() && k>0);
        hits+=k;
    }
    std::printf("Gray code points %lu, accepted %lu\n",points,hits);
}
int main(){linear();matrix();gray();}
