// Screening phases in eleven variables. See full704.md.
#ifdef NDEBUG
#error This verifier requires assertions
#endif
#include <bits/stdc++.h>
#include "moment688.cpp"
using namespace std;
using W=uint64_t;
using R=__uint128_t;
int fbit(W x){return __builtin_ctzll(x);}
template<class T> int lowbit(T x){
    if constexpr(sizeof(T)==8)return fbit(x);
    else return W(x)?fbit(x):64+fbit(x>>64);
}
struct Vec {W v[3];};
template<class F> void each(Vec u,F fn){
    for(int i=0;i<3;i++)for(W x=u.v[i];x;x&=x-1)fn(64*i+fbit(x));
}
template<class T> struct Tab{
    T data[7][256][144];
    void load(int i,int t,T value){
        if(!t)data[0][0][i]=value;
        else data[(t-1)/8][1<<((t-1)%8)][i]=value;
    }
    void finish(int n){
        for(int k=0;k<7;k++)for(int v=1;v<256;v++)for(int i=0;i<n;i++){
            int h=v&-v;
            if(v!=h)data[k][v][i]=data[k][v^h][i]^data[k][h][i];
        }
        for(int v=1;v<256;v++)for(int i=0;i<n;i++)data[0][v][i]^=data[0][0][i];
    }
    void get(W g,T *out,int n)const{
        auto a=data[0][g&255],b=data[1][g>>8&255],c=data[2][g>>16&255],d=data[3][g>>24&255];
        auto e=data[4][g>>32&255],f=data[5][g>>40&255],h=data[6][g>>48&127];
        for(int i=0;i<n;i++)out[i]=a[i]^b[i]^c[i]^d[i]^e[i]^f[i]^h[i];
    }
};
Tab<W> small;
Tab<R> large;
int cross,nk,ns;
void prepare_ranks(const vector<int>&m){
    using namespace moments688;
    init_moments(m.data(),m.size());
    Data base;
    build(base,m,{},true);
    Vec piv[55]={}; W basis[55]={};
    vector<Vec> K;
    for(int i=0;i<165;i++){
        W x=base.M[i+55][0]&((W(1)<<55)-1);
        Vec v={}; v.v[i/64]|=W(1)<<(i%64);
        while(x){
            int j=fbit(x);
            if(!basis[j]){basis[j]=x;piv[j]=v;break;}
            x^=basis[j];for(int k=0;k<3;k++)v.v[k]^=piv[j].v[k];
        }
        if(!x)K.push_back(v);
    }
    vector<R> H;
    for(int i=0;i<11;i++)H.push_back(R(1)<<i);
    for(int i=0;i<55;i++)if(!basis[i]){
        W x=W(1)<<i;
        for(int j=54;j>=0;j--)if(__builtin_parityll(x&basis[j]))x^=W(1)<<j;
        for(W y:basis)assert(!__builtin_parityll(y&x));
        H.push_back(R(x)<<11);
    }
    nk=K.size();ns=H.size();cross=165-nk;
    assert(cross==crossrank&&cross==66-ns&&nk<=144);
    // Keep only 128 columns of K and compress the other pairing.
    mt19937_64 rng(8737);
    W vec[330];for(W& x:vec)x=rng();
    for(int t=0;t<=55;t++){
        Data M;
        if(t)build(M,m,{masks[2][t-1]},false);else M=base;
        for(int i=0;i<ns;i++){
            W y=0;
            for(int j=0;j<330;j++)
                if(__builtin_parityll(W(H[i])&M.H[j][0])^__builtin_parityll(W(H[i]>>64)&M.H[j][1]))
                    y^=vec[j];
            small.load(i,t,y);
        }
        for(int i=0;i<nk;i++){
            Row v={};
            each(K[i],[&](int j){for(int k=0;k<4;k++)v[k]^=M.M[55+j][k];});
            R y=0;
            for(int j=0;j<min(128,nk);j++){
                int z=0;
                each(K[j],[&](int h){z^=int(v[(55+h)/64]>>((55+h)%64))&1;});
                y|=R(z)<<j;
            }
            large.load(i,t,y);
        }
    }
    small.finish(ns);large.finish(nk);
}
template<class T> int lower(const Tab<T>&tab, W g,int n,int target){
    alignas(64) T v[144],piv[8*sizeof(T)]={};
    tab.get(g,v,n);
    int r=0;
    for(int i=0;i<n;i++){
        T x=v[i];
        while(x){
            int k=lowbit(x);
            if(!piv[k]){
                piv[k]=x;
                if(++r>=target)return r;
                break;
            }
            x^=piv[k];
        }
    }
    return r;
}
alignas(64) signed char block[7][256][2048];
void init_spec(vector<int> const&m){
    int k=0;
    for(int z=1;z<2048;z++)if(__builtin_popcount(z)==2){
        for(int x=0;x<2048;x++)block[k/8][1<<(k%8)][x]=((x&z)==z);
        k++;
    }
    for(int i=0;i<7;i++)for(int h=1;h<256;h++)if(h&(h-1))
        for(int x=0;x<2048;x++)block[i][h][x]=block[i][h&(h-1)][x]^block[i][h&-h][x];
    for(int j=0;j<256;j++)for(int z:m)for(int x=0;x<2048;x++)
        block[0][j][x]^=((x&z)==z);
}
template<int i> inline void fht(short *q){
    for(int k=0;k<2048;k+=2*i)for(int x=k;x<k+i;x++){
        int a=q[x],b=q[x+i];q[x]=a+b;q[x+i]=a-b;
    }
    if constexpr(i<1024)fht<2*i>(q);
}
int main(int argc,char**argv){
    assert(argc==2);ios::sync_with_stdio(false);cin.tie(nullptr);
    int D=atoi(argv[1]);assert(D>=310&&D<=480&&D%2==0);
    int dim,n;cin>>dim>>n;assert(dim==11);
    vector<int> m(n);for(int &x:m){cin>>x;assert(__builtin_popcount(x)==3);}
    init_spec(m);prepare_ranks(m);
    W g,count=0,passes=0,slow=0;
    while(cin>>g){
        assert(g<(1ULL<<55));count++;
        alignas(64) short q[2048];
        auto a=block[0][g&255],b=block[1][g>>8&255],c=block[2][g>>16&255],d=block[3][g>>24&255];
        auto e=block[4][g>>32&255],f=block[5][g>>40&255],j=block[6][g>>48&127];
        for(int x=0;x<2048;x++)q[x]=1-2*(a[x]^b[x]^c[x]^d[x]^e[x]^f[x]^j[x]);
        fht<1>(q);
        short h0=0,h1=0,h2=0,h3=0;
        for(int i=0;i<2048;i++){
            short x=short(abs(q[i])>>4);
            h0+=x;h1+=max(short(x-1),short(0));h2+=max(short(x-2),short(0));h3+=max(short(x-3),short(0));
        }
        auto cap=[&](int d){
            int k=1024+d/2;
            return min({int(h0),h1+k,h2+2*k,h3+3*k})/2-128-4*d;
        };
        int e0=cap(D);
        bool sample=count%65536==1;
        int fixed=2*(1+cross);
        if(!sample&&3*fixed>e0)continue;
        int u=lower(small,g,ns,ns);
        int L=fixed+2*u;
        if(!sample&&3*L>e0)continue;
        L+=lower(large,g,nk,e0/3+1-L);
        if(!sample&&3*L>e0)continue;
        slow++;
        int exact=moments688::moment_floor(g);
        assert(exact>=L);
        if(sample||3*exact<=e0){
            for(short &x:q){assert(x%16==0);x=abs(x);}
            sort(q,q+2048,greater<short>());
            assert(e0==accumulate(q,q+1024+D/2,0)/32-128-4*D);
        }
        if(3*exact>e0)continue;
        passes++;
        int dx=D;while(dx<480&&cap(dx+2)>=3*exact)dx+=2;
        cout<<g<<' '<<exact<<' '<<e0<<' '<<dx<<' '<<h0<<' '<<h1<<' '<<h2<<' '<<h3<<'\n';
    }
    assert(cin.eof()&&count);
    cerr<<"screen "<<count<<" "<<slow<<" "<<passes<<endl;
    return 0;
}
