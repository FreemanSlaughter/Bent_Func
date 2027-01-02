// Enumerate section polars and exceptional four-forms. See n1_high712.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using U=uint64_t;
using V=__uint128_t;
#ifdef NDEBUG
#error Assertions required
#endif
int first(U x){return __builtin_ctzll(x);}
int first(V x){return U(x)?first(U(x)):64+first(U(x>>64));}
int size_of(int x){return __builtin_popcount(x);}

// Symmetric zero-diagonal matrices in eight bytes.
U pair_of(int x,int y){
    return (U(1)<<(8*x+y)) ^ (U(1)<<(8*y+x));
}
U pair_mask(int mask){
    assert(size_of(mask)==2);
    return pair_of(first(U(mask)),first(U(mask&(mask-1))));
}
int rk(U x){
    int piv[8]={},r=0;
    while(x){
        int t=x&255;x>>=8;
        while(t){
            int j=first(U(t));
            if(!piv[j]){piv[j]=t;r++;break;}
            t^=piv[j];
        }
    }
    return r;
}
int masks[70],ids[256];
U polar[8],cube[8],wedge[8][70];
vector<int> rad[8];

void prepare(){
    int n=0;
    for(int i=0;i<256;i++)if(size_of(i)==4){masks[n]=i;ids[i]=n++;}
    assert(n==70);
    U total=0;
    for(int z=0;z<8;z++){
        vector<int> p;
        if(size_of(z)&1)p.push_back(3);
        if(z&1)p.push_back(12);
        if(z&2)p.push_back(48);
        if(z&4){p.push_back(5);p.push_back(192);}
        for(int x:p)polar[z]^=pair_mask(x);
        for(int a:p)for(int b:p)if(a<b&&!(a&b))
            for(int c:p)if(c>b&&!((a|b)&c))cube[z]^=pair_mask(255^(a|b|c));
        total^=cube[z];
        for(int i=0;i<70;i++)for(int x:p)
            if(!(masks[i]&x))wedge[z][i]^=pair_mask(255^(masks[i]|x));
        for(int u=1;u<256;u++){
            int y=0;
            for(int t=u;t;t&=t-1)y^=255&(polar[z]>>(8*first(U(t))));
            if(!y)rad[z].push_back(u);
        }
        assert(rk(polar[z])==(z==0?0:z<=5?4:z==6?6:8));
        assert(rk(cube[z])==(z<6?0:z==6?2:8));
    }
    assert(rk(total)==8);
}

// All d-spaces on eight covectors. The highest bit in each row is its pivot.
template<class F> void subspaces(int d,F fn){
    for(int p=1;p<256;p++)if(size_of(p)==d){
        int rows[8]={},slot[16],k=0,n=0;
        for(int x=p;x;x&=x-1){
            rows[k]=x&-x;
            for(int y=(rows[k]-1)&~p;y;y&=y-1)
                slot[n++]=k*8+first(U(y));
            k++;
        }
        for(int j=0;j<(1<<n);j++){
            if(j){
                int h=slot[first(U(j))];
                rows[h/8]^=1<<(h%8);
            }
            fn(rows,p);
        }
    }
}
vector<int> rank_four(int n){
    vector<int> v;
    for(int a=0;a<(1<<(n*(n-1)/2));a++){
        U x=0;int k=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
            if((a>>k++)&1)x^=pair_of(i,j);
        if(rk(x)==4)v.push_back(a);
    }
    return v;
}
void odd_sections(){
    auto forms=rank_four(4);
    assert(forms.size()==28);
    map<int,int> hist;
    int seen=0;
    subspaces(4,[&](int* v,int){
        U col[6]={};int n=0;
        for(int j=0;j<4;j++)for(int k=j+1;k<4;k++){
            for(int a=v[j];a;a&=a-1)for(int b=v[k];b;b&=b-1)
                col[n]^=pair_of(first(U(a)),first(U(b)));
            n++;
        }
        for(int t:forms){
            U y=0;
            for(;t;t&=t-1)y^=col[first(U(t))];
            assert(rk(y)==4);
            seen++;
            int score=184,six=0;
            for(int j=1;j<8;j++){
                int r=rk(y^polar[j]);
                score+=array<int,5>{64,128,184,176,127}[r/2];
                six+=r==6;
            }
            if(score>=1424){
                assert(six>=4);
                hist[six]++;
            }
        }
    });
    assert(seen==5622036);
    cout<<"Rank-four base polars "<<seen<<'\n';
    for(auto [j,n]:hist)cout<<"Score at least 1424, rank-six count "<<j<<" occurrences "<<n<<'\n';
}

// Four-form obtained by wedging four covectors, indexed by squarefree masks.
V volume(int a,int b,int c,int d){
    V v=0;
    for(int i=a;i;i&=i-1)for(int j=b&~(i&-i);j;j&=j-1){
        int p=(i&-i)|(j&-j);
        for(int k=c&~p;k;k&=k-1){
            int q=p|(k&-k);
            for(int l=d&~q;l;l&=l-1)v^=V(1)<<ids[q|(l&-l)];
        }
    }
    return v;
}
U product(int z,V x){
    U y=0;for(;x;x&=x-1)y^=wedge[z][first(x)];
    return y;
}
int derivative_bound(int z,V x){
    for(int u:rad[z])for(int v:rad[z])if(u<v){
        U s=0;
        for(V y=x;y;y&=y-1){
            int m=masks[first(y)];
            for(int a=m&u;a;a&=a-1)for(int b=m&v&~(a&-a);b;b&=b-1)
                s^=pair_mask(m^(a&-a)^(b&-b));
        }
        if(s&&s!=polar[z])return 8;
    }
    return 0;
}
int check(V x,int needed){
    int w=0;
    for(int i=1;i<8;i++){
        int r=rk(cube[i]^product(i,x));
        if(r)w+=r+2;
    }
    if(w>=needed)return 0;
    for(int i=1;i<=5;i++)if(cube[i]==product(i,x))w+=derivative_bound(i,x);
    assert(w>=needed);
    return 1;
}

void small_words(){
    int n=0,extra=0;
    subspaces(4,[&](int* v,int){
        n++;
        extra+=check(volume(v[0],v[1],v[2],v[3]),24);
    });
    cout<<"Weight 16 forms "<<n<<" needing radical test "<<extra<<'\n';
    assert(n==200787);
    auto forms=rank_four(6);
    assert(forms.size()==18228);
    n=extra=0;
    subspaces(2,[&](int* v,int pivots){
        int free[6]={},l=0;
        for(int j=0;j<8;j++)if(!(pivots>>j&1))free[l++]=1<<j;
        V coeff[15];int k=0;
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)
            coeff[k++]=volume(v[0],v[1],free[i],free[j]);
        // Tabulate products with each of three groups of five coefficients.
        U tab[3][32][8]={};
        for(int i=0;i<3;i++)for(int a=1;a<32;a++)for(int j=1;j<8;j++)
            tab[i][a][j]=tab[i][a&(a-1)][j]^product(j,coeff[5*i+first(U(a))]);
        for(int x:forms){
            n++;
            int cnt=0;
            for(int j=1;j<8;j++)
                cnt+=(tab[0][x&31][j]^tab[1][(x>>5)&31][j]^tab[2][x>>10][j]^cube[j])!=0;
            // At least four nonzero blocks give a total cost of at least 16.
            if(cnt>=4)continue;
            V g=0;
            for(int y=x;y;y&=y-1)g^=coeff[first(U(y))];
            extra+=check(g,16);
        }
    });
    assert(n==10795*18228);
    cout<<"Weight 24 forms "<<n<<" needing radical test "<<extra<<'\n';
}

int main(){
    prepare();
    odd_sections();
    small_words();
}
