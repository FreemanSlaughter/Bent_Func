// Exhaust the affine completions of the residue masks. See b210_fp704.md.
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
#ifdef NDEBUG
#error "Assertions required"
#endif
using Table=map<tuple<int,int,int>,int>;
const vector<int> A={7,641,770,1048,1120};
vector<int> B;

// Rank of affine-against-quadratic moments on (1+T)R(T).
int gram(W mask,int lin,int bit,int w){
    vector<int> terms=A;
    for(int i=0;i<55;i++)if((mask>>i)&1)terms.push_back(B[i]);
    W M[11]={},piv[55]={};
    int G[12]={},weight=0,cut=0;
    for(int x=0;x<2048;x++){
        int n=bit+__builtin_popcount(lin&x);
        for(int z:terms)n+=(z&x)==z;
        weight+=n%2;
        if(x<512)cut+=n%2;
        if(n%4!=2)continue;
        W pairs=0;
        for(int i=0;i<55;i++)if((B[i]&x)==B[i])pairs|=W(1)<<i;
        int v=2*x+1;
        for(int i=0;i<12;i++)if(v>>i&1)G[i]^=v;
        for(int i=0;i<11;i++)if(x>>i&1)M[i]^=pairs;
    }
    assert(weight==w);
    if(w==704)assert(!mask&&!lin&&!bit);
    if(w==736)assert(cut==64);
    // The constant row against quadratic columns is already in G.
    for(int x:G)assert(!x);
    int r=0;
    for(W x:M)while(x){
        int h=__builtin_ctzll(x);
        if(!piv[h]){piv[h]=x;r++;break;}
        x^=piv[h];
    }
    assert(r>0);
    return r;
}

alignas(64) short part[7][256][2048];
int main(){
    for(int i=0;i<2048;i++)if(__builtin_popcount(i)==2)B.push_back(i);
    for(int x=0;x<2048;x++)for(int z:A)part[0][0][x]^=(x&z)==z;
    for(int i=0;i<7;i++)for(int j=1;j<(i==6?128:256);j++){
        int z=B[8*i+__builtin_ctz(j)];
        for(int x=0;x<2048;x++)part[i][j][x]=part[i][j&(j-1)][x]^((x&z)==z);
    }
    W q;
    int count=0;
    Table table;
    while(cin>>q){
        assert(q<(W(1)<<55));
        count++;
        alignas(64) short a[2048]={};
        for(int j=0;j<7;j++){
            auto p=part[j][q>>(8*j)&255];
            for(int x=0;x<2048;x++)a[x]^=p[x];
        }
        for(short& x:a)x=1-2*x;
        for(int d=1;d<2048;d*=2)for(int i=0;i<2048;i+=2*d)for(int j=i;j<i+d;j++){
            int x=a[j],y=a[j+d];a[j]=x+y;a[j+d]=x-y;
        }
        for(int x=0;x<2048;x++){
            int w=1024-abs(a[x])/2;
            if(w>=792)continue;
            assert(w>=704);
            int r=gram(q,x,a[x]<0,w);
            int b=2*r+2+(w==736?16:0);
            int d=2*((16+7*w+12*b+31)/32);
            assert(w==704||d>=346);
            table[{w,r,d}]++;
        }
    }
    assert(cin.eof()&&count==108716);
    cout<<"Weight, moment rank, D floor before b210 argument, occurrences\n";
    for(auto p:table){
        auto [w,r,d]=p.first;
        cout<<w<<" "<<r<<" "<<d<<" "<<p.second<<"\n";
    }
}
