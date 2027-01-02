// Check the six-bit fibre bound in h80_ff704.md, starting with the original masks.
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
int f[32],order[32];
vector<Row> equations[32];
Row base[256];
int piv[256],n,nvar,degree,nodes;
bool possible(int depth,int budget){
    ++nodes;
    if(depth==32)return true;
    int saved=n, x=order[depth];
    // Try requiring the top part to vanish on this inactive fibre.
    bool ok=true;
    for(Row v:equations[x]){
        int a;
        while((a=v.lead())!=256){
            if(a==nvar){ok=false;break;}
            if(base[a].lead()!=256)v.add(base[a]);
            else{base[a]=v;piv[n++]=a;break;}
        }
        if(!ok||(degree==3&&n==nvar)){ok=false;break;}
    }
    if(ok&&possible(depth+1,budget))return true;
    while(n>saved)base[piv[--n]]=Row{};
    // Or pay the minimum cost for this nonzero restriction.
    int cost=f[x]?1:2;
    return budget>=cost&&possible(depth+1,budget-cost);
}
void test(int d,int budget){
    degree=d;
    vector<int>A,B;
    for(int i=0;i<64;i++)if(pc(i)==d)A.push_back(i);
    for(int i=0;i<32;i++)if(pc(i)<=4-d)B.push_back(i);
    nvar=A.size()*B.size();
    assert(nvar==(d==3?120:240));
    n=nodes=0;fill(base,base+256,Row{});
    for(int x=0;x<32;x++){
        equations[x].clear();
        for(int j=0;j<64;j++)if(pc(j)==d+bool(f[x])){
            // Wedge with f[x] on a proper hyperplane. Otherwise use the identity.
            Row q;
            for(unsigned a=0;a<A.size();a++)if((!f[x]&&A[a]==j)||
                (f[x]&&(j&A[a])==A[a]&&((j^A[a])&f[x]))){
                for(unsigned b=0;b<B.size();b++)if((x&B[b])==B[b])
                    q.flip(a*B.size()+b);
                if(d==2&&(A[a]&f[x])==A[a])q.flip(nvar);
            }
            equations[x].push_back(q);
        }
    }
    assert(!possible(0,budget));
    cout<<"degree "<<degree<<", "<<nvar<<" coefficients, budget "<<budget
        <<", "<<nodes<<" nodes, no solution\n";
}
int main(){
    string line;
    for(int i=0;i<=80;i++)assert(getline(cin,line));
    istringstream row(line);
    int d;
    row>>d;assert(d==11);
    int t[2048]={};
    for(int m;row>>m;){
        assert(m>=0&&m<2048&&pc(m)<=3);
        for(int v=0;v<2048;v++)t[v]^=(v&m)==m;
    }
    for(int x=0;x<32;x++){
        int u=(x&3)+((x>>2)<<8);
        for(int i=0;i<6;i++)f[x]|=t[u|(4<<i)]<<i;
        for(int y=0;y<64;y++)assert(t[u|(y<<2)]==pc(y&f[x])%2);
    }
    assert(count(f,f+32,0)==10);
    int hits=0;
    for(int a=1;a<64;a++)for(int b=a+1;b<64;b++){
        int v=0;
        for(int z:f)if(z&&!(pc(z&a)%2)&&!(pc(z&b)%2))v++;
        hits=max(hits,v);
    }
    assert(hits==10);
    cout<<"h80, ten zero labels, at most "<<hits<<" nonzero values in a four-space\n";
    iota(order,order+32,0);
    stable_sort(order,order+32,[](int a,int b){return (!f[a])>(!f[b]);});
    test(3,11);
    test(2,5);
}
