// Incremental one-cut spectral thresholds at weight 688.
#define THRESHOLD_LIBRARY
#include "screen_boundary680.cpp"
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
        total++;int m=fastspec(g,s);
        if(total%100000==1){ Step u[360];assert(spec(g,u)==m);if(m)assert(u[0].e==s[0].e); }
        if(!m)continue;
        passed++;
        int e=s[0].e,best=minE;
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
