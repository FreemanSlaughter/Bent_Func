// Odd correction support bound for an arbitrary cubic on eleven bits.
// Coordinate and pair bit order as in gen_t672.cpp. See moment688.md.
#include <array>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <vector>
using namespace std;
namespace moments688 {
using U=uint64_t;
using Row=array<U,4>;
struct Data{
 Row M[220]; // degrees two and three against degrees two and three
 Row H[330]; // degree four against degrees one and two
};
static Data tables[7][256];
static int crossrank;
static vector<int> masks[5];
template<int words> int rank(const Row *v,int n){
 Row piv[64*words]={};
 int r=0;
 for(int i=0;i<n;i++){
    Row h=v[i];
    for(int j=0;j<words;j++)while(h[j]){
        int b=64*j+__builtin_ctzll(h[j]);
        if(piv[b][j]){
           for(int k=j;k<words;k++)h[k]^=piv[b][k];
        }else{piv[b]=h;r++;goto next;}
    }
    next:;
 }
 return r;
}
void combine(Data& a,const Data& b){
 for(int i=0;i<220;i++)for(int j=0;j<4;j++)a.M[i][j]^=b.M[i][j];
 for(int i=0;i<330;i++)for(int j=0;j<2;j++)a.H[i][j]^=b.H[i][j];
}
void build(Data& h,const vector<int>& triples,const vector<int>& terms,bool constant){
 int c[2048]={};
 if(constant){
    for(int x:triples)for(int y:triples)if(x<y)c[x|y]^=1;
 }
 for(int x:terms)for(int y:triples)c[x|y]^=1;
 int m[2048]={};
 for(int x=0;x<2048;x++)if(c[x]&&__builtin_popcount(x)>=5){
    m[2047^x]^=1;
    if(__builtin_popcount(x)==6)for(int s=x;s;s&=s-1)m[2047^x^(s&-s)]^=1;
 }
 h={};
 vector<int> A=masks[2];A.insert(A.end(),masks[3].begin(),masks[3].end());
 for(int i=0;i<220;i++)for(int j=0;j<220;j++)
    h.M[i][j/64]|=U(m[A[i]|A[j]])<<(j%64);
 A=masks[1];A.insert(A.end(),masks[2].begin(),masks[2].end());
 for(int i=0;i<330;i++)for(int j=0;j<66;j++)
    h.H[i][j/64]|=U(m[masks[4][i]|A[j]])<<(j%64);
}
extern "C" void init_moments(const int *a,int n){
 for(auto&v:masks)v.clear();
 for(int x=0;x<2048;x++)if(__builtin_popcount(x)<=4)masks[__builtin_popcount(x)].push_back(x);
 vector<int> triples,terms;
 for(int i=0;i<n;i++){
    assert(a[i]>=0&&a[i]<2048&&__builtin_popcount(a[i])<=3);
    if(__builtin_popcount(a[i])==3)triples.push_back(a[i]);
    if(__builtin_popcount(a[i])==2)terms.push_back(a[i]);
 }
 Data base;
 build(base,triples,terms,true);
 crossrank=rank<4>(base.M,55);
 for(int j=0;j<7;j++){
    auto &t=tables[j];
    t[0]={};
    for(int v=1;v<256;v++){
        if(v&(v-1)){t[v]=t[v&(v-1)];combine(t[v],t[v&-v]);}
        else{
            int k=8*j+__builtin_ctz(v);
            if(k<55)build(t[v],triples,{masks[2][k]},false);
            else t[v]={};
        }
    }
 }
 for(Data& h:tables[0])combine(h,base);
}
extern "C" int moment_floor(uint64_t g){
 assert(g<(1ULL<<55));
 Data h=tables[0][g&255];
 for(int j=1;j<7;j++)combine(h,tables[j][(g>>(8*j))&255]);
 // Rows of degrees 1,2 against 3 and 4. Degree 1 against 3 is zero.
 Row a[495];
 copy(h.H,h.H+330,a);
 for(int i=0;i<165;i++){
    U v=h.M[55+i][0]&((U(1)<<55)-1);
    a[330+i]={v<<11,v>>53,0,0};
 }
 int d=1+rank<2>(a,495);
 return 2*(d-crossrank)+rank<4>(h.M,220);
}
}
