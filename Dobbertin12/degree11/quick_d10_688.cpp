// Incremental one-cut spectral thresholds at weight 688.
#define THRESHOLD_LIBRARY
#include "screen_boundary680.cpp"
#ifdef __AVX512BW__
#include <immintrin.h>
#endif
int corecap(U g){
    alignas(64) short q[1024];
    auto a=block[0][g&255],b=block[1][g>>8&255],c=block[2][g>>16&255],d=block[3][g>>24&255];
    auto e=block[4][g>>32&255],f=block[5][g>>40&255];
    for(int x=0;x<1024;x++)q[x]=1-2*(word[x]^a[x]^b[x]^c[x]^d[x]^e[x]^f[x]);
    for(int i=1;i<1024;i*=2)for(int k=0;k<1024;k+=2*i)for(int x=k;x<k+i;x++){
        int a=q[x],b=q[x+i];q[x]=a+b;q[x+i]=a-b;
    }
    unsigned v=g>>45;
    int k=1024+minD/2;
    int t=((q[0]+q[v])&16)?1:0;
    short h=0,l=0;
#ifdef __AVX512BW__
    const __m512i mask=_mm512_xor_si512(_mm512_set1_epi16(v&31),
       _mm512_set_epi16(31,30,29,28,27,26,25,24,23,22,21,20,19,18,17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0));
    __m512i H=_mm512_setzero_si512(),L=H,sub=_mm512_set1_epi16(t+2);
    for(unsigned i=0;i<1024;i+=32){
        __m512i x=_mm512_load_si512(q+i);
        __m512i y=_mm512_permutexvar_epi16(mask,_mm512_load_si512(q+(i^(v&~31))));
        __m512i a=_mm512_srli_epi16(_mm512_abs_epi16(_mm512_add_epi16(x,y)),4);
        __m512i b=_mm512_srli_epi16(_mm512_abs_epi16(_mm512_sub_epi16(x,y)),4);
        H=_mm512_add_epi16(H,_mm512_add_epi16(a,b));
        L=_mm512_add_epi16(L,_mm512_add_epi16(_mm512_subs_epu16(a,sub),_mm512_subs_epu16(b,sub)));
    }
    alignas(64) short hs[32],ls[32];
    _mm512_store_si512(hs,H);_mm512_store_si512(ls,L);
    for(int j=0;j<32;j++){h+=hs[j];l+=ls[j];}
#else
    for(unsigned i=0;i<1024;i++){
        int a=abs(q[i]+q[i^v])>>4,b=abs(q[i]-q[i^v])>>4;
        h+=a+b;l+=max(0,a-t-2)+max(0,b-t-2);
    }
#endif
    return min(h+(k-2048)*t,l+(t+2)*k)/2-128-4*minD;
}
struct Cache{
    struct Rec{unsigned x;int h;};
    vector<Rec> table;
    int k[7][256];
    int reduce[28]={};
    int red(int h)const{
        for(int i=27;i>=0;i--)if(h>>i&1)h^=reduce[i];
        return h;
    }
    Cache(Cut& c):table(1<<18){
        for(int i=1;i<8;i++){
            for(int j=0;j<8;j++)assert((c.pr[i]^c.pr[j]^c.pr[0])==c.pr[i^j]);
            int h=red(c.pr[i]^c.pr[0]);
            if(h)reduce[31-__builtin_clz(h)]=h;
        }
        for(int i=0;i<7;i++)for(int j=0;j<256;j++)k[i][j]=red(c.lookup[i][j]);
    }
    int key(U g)const{
        int a=0;
        for(int i=0;i<7;i++,g>>=8)a^=k[i][g&255];
        return a;
    }
};
int T[59049][1001];
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    weight=688;initialize(argv[1]);
    int out=atoi(argv[2]);
    minD=2*((1208+3*out+7)/8);
    for(int h=0;h<59049;h++){
        int s=0;for(int j=0;j<5;j++)s+=h/rpow[j]%9;
        if(s!=8)continue;
        int low=4095;
        for(int e=1000;e>=144;e--){
            int need=out+tfloor[h][e];
            int d=2*((1208+3*need+7)/8);
            int z=e+13*(d-minD)/4;
            T[h][e]=low=min(low,z);
        }
    }
    vector<Cache> M;
    for(auto&c:all)M.emplace_back(c);
    int total=0,passed=0,n=0,z=0;
    U g;
    Step s[360];
    while(cin>>g){
        total++;if(total%1000000==0)cerr<<"tick "<<total<<" "<<clock()/1e6<<"s"<<endl;int e=corecap(g);bool m=e>=minE;
        if(total%100000==1){ Step u[360];assert(bool(spec(g,u))==m);if(m)assert(u[0].e==e); }
        if(!m)continue;
        passed++;
        int best=minE;
        for(int j=0;j<nc;j++){
            auto &L=M[j];
            unsigned k=L.key(g)+1;
            auto &r=L.table[(k*2654435761U)>>14];
            if(k!=r.x){
                ++z;
                auto &c=all[j];
                int h=c.load(g),p=evalcut(c.p);
                int v=max(minE,p);assert(v<4096);
                int need=v>1000?4095:T[h][v];
                r={k,need*4096+v};
            }
            if(r.h/4096>e){best=4095;break;}
            best=max(best,r.h%4096);
        }
        if(best<=e){
            n++;
            cout<<g<<" "<<e<<" "<<best<<"\n";
        }
    }
    cerr<<"stages "<<total<<" "<<passed<<" "<<z<<" "<<n<<endl;
}
