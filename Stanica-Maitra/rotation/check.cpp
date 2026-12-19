// Enumerate quartics after projection to linear equations in the last bits.
#include <cstdint>
#include <iostream>
#include <cassert>
#include <cstdlib>
using namespace std;
using U=uint64_t;
using Wide=__uint128_t;
int n,l,d;
struct Vec {
    U v[23]{};
    Vec& operator^=(const Vec& b){
        for(int i=0;i<=d;i++)v[i]^=b.v[i];
        return *this;
    }
};
Vec F,A[25],B[25][25],C[25][25][25];
Wide constants, linear[47],quad[47][47],cubic[47][47][47];
U table[47][256],all=0,consistent=0,candidates=0,passed=0,zero_ok=0,bent=0;
int bit(U x){return __builtin_ctzll(x);}
void final_check(U x){
    U a[256]={};
    for(U r=x;r;r&=r-1){
        auto t=table[bit(r)];
        for(int j=0;j<256;j++)a[j]^=t[j];
    }
    int s=0;
    for(U w:a)s+=__builtin_popcountll(w);
    if(abs(16384-2*s)!=128)return;
    ++zero_ok;
    int t=0;
    for(U w:a)t+=__builtin_popcountll(w&0xaaaaaaaaaaaaaaaaULL);
    if(abs(4*t-2*s)!=128)return;
    int w[16384];
    for(int i=0;i<16384;i++)w[i]=1-2*int(a[i/64]>>(i%64)&1);
    for(int j=1;j<16384;j*=2)
        for(int i=0;i<16384;i++)if(!(i&j)){
            int u=w[i],v=w[i+j];w[i]=u+v;w[i+j]=u-v;
        }
    for(int c:w)if(abs(c)!=128)return;
    ++bent;cout<<"Bent witness "<<x<<endl;
}
void check_original(U x){
    Wide y=constants;
    for(U r=x;r;r&=r-1){
        int i=bit(r);y^=linear[i];
        for(U q=r&(r-1);q;q&=q-1){
            int j=bit(q);y^=quad[i][j];
            for(U p=q&(q-1);p;p&=p-1)y^=cubic[i][j][bit(p)];
        }
    }
    if(!y){++passed;final_check(x);}
}
void solve(U x){
    ++all;
    U possible=0;
    for(int i=1;i<=d;i++)possible|=F.v[i];
    if(F.v[0]&~possible)return;
    U piv[64]={},label[64],ker[23];
    int k=0;
    for(int i=0;i<d;i++){
        U v=F.v[i+1],z=U(1)<<(l+i);
        while(v){
            int j=bit(v);
            if(!piv[j]){piv[j]=v;label[j]=z;break;}
            v^=piv[j];z^=label[j];
        }
        if(!v)ker[k++]=z;
    }
    U v=F.v[0];
    while(v){
        int j=bit(v);
        if(!piv[j])return;
        v^=piv[j];x^=label[j];
    }
    ++consistent;
    candidates+=U(1)<<k;
    for(U i=0;i<(U(1)<<k);i++){
        if(i)x^=ker[bit(i)];
        check_original(x);
    }
}
// Substitute outer variables from highest to lowest. When setting bit i,
// only terms in the unassigned lower variables have to be updated.
void toggle(int i){
    F^=A[i];
    for(int j=0;j<i;j++){
        A[j]^=B[j][i];
        for(int k=0;k<j;k++)B[k][j].v[0]^=C[k][j][i].v[0];
    }
}
void visit(int i,U mask){
    if(i<0){solve(mask);return;}
    visit(i-1,mask); toggle(i);
    visit(i-1,mask|(U(1)<<i));toggle(i);
}
int main(){
    int m;cin>>n>>l>>m;d=n-l;
    assert(n<=47&&l<=25&&d<=22);
    for(int j=0;j<m;j++){
        U mask,u,lo,hi;cin>>mask>>u>>lo>>hi;
        Wide v=lo|(Wide(hi)<<64);
        int a[3],k=0;
        for(U t=mask;t;t&=t-1)a[k++]=bit(t);
        if(k==0)constants=v;
        if(k==1)linear[a[0]]=v;
        if(k==2)quad[a[0]][a[1]]=v;
        if(k==3)cubic[a[0]][a[1]][a[2]]=v;
        if(!u)continue;
        assert(__builtin_popcountll(mask>>l)<=1);
        int z=(mask>>l)?1+a[--k]-l:0;
        if(!k)F.v[z]=u;
        if(k==1)A[a[0]].v[z]=u;
        if(k==2)B[a[0]][a[1]].v[z]=u;
        if(k==3)C[a[0]][a[1]][a[2]].v[z]=u;
    }
    for(int i=0;i<n;i++)for(auto& x:table[i])cin>>x;
    assert(cin);
    visit(l-1,0);
    cout<<"Outer assignments "<<all<<", consistent "<<consistent<<", candidate vectors "<<candidates<<endl;
    cout<<"All cubics "<<passed<<", also zero frequency "<<zero_ok<<", bent "<<bent<<endl;
    assert(all==(U(1)<<l));
    return bent?1:0;
}
