// Compute the least weight in each nine-dimensional cubic coset modulo quadratics.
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
int peak(Block h){
    transform<128>(h);
    short p=0;
    for(short x:h)p=max(p,short(abs(x)));
    return p;
}
Block sign(int v){
    Block b;
    for(int i=0;i<256;i++)b[i]=(i&v)==v?-1:1;
    return b;
}
void mul(Block &h,const Block &g){for(int i=0;i<256;i++)h[i]*=g[i];}
using L=uint64_t;
L pos9[512],bas9[36];
int pairs[36];
void setup(const vector<int>& A){
    int k=0;
    for(int m=0;m<512;m++)if(__builtin_popcount(m)==2)pairs[k]=m,pos9[m]=1ull<<k++;
    memset(bas9,0,sizeof(bas9));
    for(int i=1;i<512;i*=2){
        L q=0;
        for(int v:A)if(v&i)q^=pos9[v^i];
        while(q){
            int j=63-__builtin_clzll(q);
            if(!bas9[j]){bas9[j]=q;break;}q^=bas9[j];
        }
    }
}
L reduce(L a){
    for(int j=35;j>=0;j--)if(a>>j&1)a^=bas9[j];
    return a;
}
int main(){
    ofstream list("corrections");
    unsigned pos[256]={},cnt=0;
    for(int i=0;i<256;i++)if(__builtin_popcount(i)==2)pos[i]=1u<<cnt++;
    vector<int> last;
    vector<short> table;
    unsigned basis[28]={},mask=0;
    string s;int serial=0;
    while(getline(cin,s)){
        istringstream in(s);int n,a;string mass;in>>n>>mass;
        if(n!=9)continue;
        vector<int> b;unsigned d=0;
        vector<int>A;
        while(in>>a){A.push_back(a);if(a<256)b.push_back(a);else d^=pos[a-256];}
        setup(A);
        if(b.empty()){assert(d==0);cout<<serial++<<" 0\n";continue;}
        if(b!=last){
            last=b; Block h;h.fill(1);
            for(int t:b)mul(h,sign(t));
            memset(basis,0,sizeof(basis));
            for(int bit=1;bit<256;bit*=2){
                unsigned v=0;
                for(int t:b)if(t&bit)v^=pos[t^bit];
                while(v){
                    int j=31-__builtin_clz(v);
                    if(!basis[j]){basis[j]=v;break;}
                    v^=basis[j];
                }
            }
            mask=0;vector<Block> gens;
            for(int t=0;t<256;t++)if(pos[t]&&!basis[__builtin_ctz(pos[t])]){
                mask|=pos[t];gens.push_back(sign(t));}
            table.resize(1u<<gens.size());

            for(unsigned i=0;i<table.size();i++){
                if(i)mul(h,gens[__builtin_ctz(i)]);
                table[i^(i>>1)]=peak(h);
            }
        }
        for(int j=27;j>=0;j--)if(d>>j&1)d^=basis[j];
        assert(!(d&~mask));
        unsigned k=0,j=0;
        for(int i=0;i<28;i++)if(mask>>i&1)k|=((d>>i)&1)<<j++;
        int m=0;
        for(unsigned i=0;i<table.size();i++)m=max(m,table[i]+table[i^k]);
        cout<<serial<<" "<<256-m/2<<endl;
        // Record near-minimizing nine-bit quadratic corrections for the joint test.
        if(!set<int>{17,22,23,39,48,49,50,84}.count(serial)){serial++;continue;}
        int thresh=(serial==49||serial==23||serial==22)?128:144;
        map<L,int> out;
        for(unsigned i=0;i<table.size();i++)if(table[i]+table[i^k]>=thresh){
            L q=0;int z=0;
            for(int t=0;t<28;t++)if(mask>>t&1)q|=L((i>>z++)&1)<<t;
            Block h;h.fill(1);
            for(int v:b)mul(h,sign(v));
            for(L t=q;t;t&=t-1)mul(h,sign(pairs[__builtin_ctzll(t)]));
            Block g=h;
            for(int v:A)if(v>=256)mul(g,sign(v-256));
            transform<128>(g);transform<128>(h);
            for(int u=0;u<256;u++)for(int v=0;v<256;v++){
                int value=abs(h[u])+abs(g[v]);
                if(value>=thresh){
                    L hq=reduce(q+(L(u^v)<<28));
                    out[hq]=max(value,out[hq]);
                }
            }
        }

        for(auto [v,p]:out){list<<serial<<" "<<v<<" "<<256-p/2<<"\n";}
        serial++;
    }
    assert(serial==349);
}
