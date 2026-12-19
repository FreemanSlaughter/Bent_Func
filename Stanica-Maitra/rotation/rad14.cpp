// Walsh screening for rad14.py
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -march=native -std=c++20 rad14.cpp -o rad14
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using Word = uint64_t;
using Table = array<Word,19>;
Table basis[73];

Table sum(Table a,const Table &b){
    for(int i=0;i<19;++i) a[i]^=b[i];
    return a;
}

const int freq[]={0,16383,127,129,1,3,5,9,11,7,13,15,387,645,1419,19,23,51};
constexpr int nfreq=size(freq);
map<int,Table> groups[nfreq];
int owner[16384];
using Counts = array<Word,nfreq+1>;
map<array<int,3>,Counts> stats;

void read_tables(){
    // For each frequency group the orbits with equal character sum.
    for(int j=0;j<1182;++j){
        int n;
        cin>>n;
        assert((n==14)==(j<1161));
        vector<int> x(n);
        for(int &v:x){cin>>v;owner[v]=j;}
        if(j==1161)assert(n==2 && x[0]==127);
        for(int i=0;i<nfreq;++i){
            int c=0;
            for(int v:x)c+=1-2*(popcount(unsigned(v&freq[i]))%2);
            if(c)groups[i][c][j/64]|=Word(1)<<(j%64);
        }
    }
    for(auto &row:basis)for(Word &w:row)cin>>w;
    assert(cin);
}

Table read_mask(){
    Table a{};
    for(int h=0;h<2;++h){
        Word m;
        cin>>m;
        assert(cin && (h==0 || m<512));
        while(m){
            a=sum(a,basis[h*64+countr_zero(m)]);
            m&=m-1;
        }
    }
    return a;
}

inline bool weight_check(const Table &t){
    // The diagonal signs sum to zero. The length-two orbit is bit 1161.
    int w=0;
    for(int i=0;i<18;++i)w+=popcount(t[i]);
    w+=popcount(t[18]&511UL);
    int a=(t[18]>>9)&1;
    int W=14*(1161-2*w)+2*(1-2*a);
    return W==128 || W==-128;
}

bool remaining(const Table &t,Counts &counts){
    for(int i=1;i<nfreq;++i){
        int W=0;
        for(auto &[c,b]:groups[i]){
            int v=0;
            for(int j=0;j<19;++j)v+=popcount(t[j]&b[j]);
            W-=2*c*v;
        }
        if(W!=128 && W!=-128)return false;
        ++counts[i+1];
    }
    return true;
}

int first_fail(const Table &t){
    int w[16384];
    for(int i=0;i<16384;++i)w[i]=1-2*int((t[owner[i]/64]>>(owner[i]%64))&1);
    for(int d=1;d<16384;d*=2)for(int i=0;i<16384;i++)if(!(i&d)){
        int a=w[i],b=w[i+d];w[i]=a+b;w[i+d]=a-b;
    }
    for(int i=0;i<16384;++i)if(abs(w[i])!=128)return i;
    return -1;
}
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    read_tables();
    int a,q,t,k;
    while(cin>>a>>q>>t>>k){
        assert(0<=k && k<31);
        auto &counts=stats[{a,q,t}];
        Table v=read_mask();
        vector<Table> gen(k);
        for(auto &g:gen)g=read_mask();
        counts[0]+=Word(1)<<k;
        for(unsigned j=0;j<(1u<<k);++j){
            if(j){
                const auto &step=gen[countr_zero(j)]; // Gray code
                for(int i=0;i<19;++i)v[i]^=step[i];
            }
            if(!weight_check(v))continue;
            ++counts[1];
            if(remaining(v,counts)){
                if(first_fail(v)==-1){
                    cerr<<"Unresolved candidate "<<a<<" "<<q<<" "<<t<<" "<<j<<"\n";
                    return 1;
                }
            }
        }
    }
    assert(cin.eof() && stats.size()==12);
    cout<<"alpha Q Omega total";
    for(int v:freq)cout<<" "<<v;
    cout<<"\n";
    for(auto &[u,c]:stats){
        for(int h:u)cout<<h<<" ";
        for(auto n:c)cout<<n<<" ";
        cout<<"\n";
    }
    cout<<"All candidates excluded.\n";
}
