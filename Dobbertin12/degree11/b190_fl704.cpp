// Without arguments check b190 at weights 712,..,744. With a stop
// weight, emit all affine completions of weight strictly between 704 and stop.
// The stream comes from gen_fp704.cpp --large. See b190_fl704.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
constexpr int N=2048;
using Word=array<short,N>;
static Word table[7][256];

template<int d> void walsh(Word& w){
    for(int k=0;k<N;k+=2*d)
        for(int j=k;j<k+d;j++){
            int a=w[j],b=w[j+d];
            w[j]=a+b;
            w[j+d]=a-b;
        }
    if constexpr(d<N/2)walsh<2*d>(w);
}

bool has_flat(const Word& w,int a,int sign){
    // Test the four affine translates for each pair of independent normals.
    for(int i=1;i<N;i++)for(int j=i+1;j<N;j++){
        if((i^j)<j)continue; // one basis per two-space
        int x=w[a],y=w[a^i],z=w[a^j],t=w[a^i^j];
        for(int h:{-1,1})for(int k:{-1,1})
            if(sign*(x+h*y+k*z+h*k*t)==4*(512-2*64))return true;
    }
    return false;
}

int main(int argc,char**argv){
    assert(argc<=2);
    int stop=argc==2?atoi(argv[1]):752;
    assert(stop>=712&&stop<=824);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int d,n;
    cin>>d>>n;
    assert(d==11&&n>0);
    vector<int> A(n);
    for(int& t:A){cin>>t;assert(t>0&&t<N&&__builtin_popcount(t)==3);}
    if(argc==1){
        assert((A==vector<int>{7,536,641,1120,1153,1792}));
        // Parity of disjoint triples of monomials, in each set of nine variables.
        int top[N]={};
        for(int a:A)for(int b:A)for(int c:A)
            if(a<b&&b<c&&!(a&b)&&!((a|b)&c))top[a|b|c]^=1;
        assert(count(top,top+N,1)==1);
    }
    int i=0;
    for(int t=1;t<N;t++)if(__builtin_popcount(t)==2){
        for(int x=0;x<N;x++)table[i/8][1<<(i%8)][x]=((x&t)==t);
        i++;
    }
    assert(i==55);
    for(int k=0;k<7;k++)for(int j=1;j<256;j++)if(j&(j-1))
        for(int x=0;x<N;x++)
            table[k][j][x]=table[k][j&(j-1)][x]^table[k][j&-j][x];
    for(int j=0;j<256;j++)for(int t:A)for(int x=0;x<N;x++)
        table[0][j][x]^=((x&t)==t);
    uint64_t mask=0,rows=0,small[5]={};
    while(cin>>mask){
        assert(mask<(1ULL<<55));
        rows++;
        Word w=table[0][mask&255];
        for(int k=1;k<7;k++){
            auto& r=table[k][(mask>>(8*k))&255];
            for(int x=0;x<N;x++)w[x]^=r[x];
        }
        for(int x=0;x<N;x++)w[x]=1-2*w[x];
        walsh<1>(w);
        int peak=0;
        for(int v:w)peak=max(peak,abs(v));
        if(2048-peak>=2*stop)continue;
        for(int a=0;a<N;a++){
            int wt=(N-abs(w[a]))/2;
            if(wt<=704||wt>=stop)continue;
            if(argc==2){
                cout<<mask<<' '<<a<<' '<<(w[a]<0)<<' '<<wt<<'\n';
                continue;
            }
            assert(wt%8==0&&has_flat(w,a,w[a]>0?1:-1));
            small[(wt-712)/8]++;
        }
    }
    assert(cin.eof()&&rows);
    if(argc==2){cerr<<rows<<'\n';return 0;}
    cout<<"Quadratic masks " <<rows<<'\n';
    cout<<"All terms in the weight range admit a nine-flat of weight 64.\n";
    for(int j=0;j<5;j++)cout<<712+j*8<<" count "<<small[j]<<'\n';
}
