// Direct screens on a stream of quadratic masks, reused from high640pairs.cpp.
#include "high640pairs.cpp"
static short word[2048], block[7][256][2048];
struct Cut {
    int pr[8], lookup[7][256], p[8];
    int load(U g){
        int m=0, s=0;
        for(int j=0;j<7;j++,g>>=8)m^=lookup[j][g&255];
        for(int i=0;i<8;i++)s+=rpow[half(p[i]=pr[i]^m)];
        return s;
    }
};
int weight=672;
int M[59049][48], w[48], n_w, nc, dim, inc, minD,minE;
vector<Cut> all;
struct Step {int b,e;};
unsigned char tfloor[59049][1001];
void initialize(string path){
    ifstream in(path);
    in>>dim>>inc>>minD>>minE>>nc>>n_w;
    assert(n_w>0&&n_w<=48&&nc>0);
    all.resize(nc);
    for(int i=0;i<n_w;i++)in>>w[i];
    int Y[5][48];
    for(int j=0;j<5;j++)for(int i=0;i<n_w;i++)in>>Y[j][i];
    for(int h=0;h<59049;h++){
        int s=0;for(int j=0;j<5;j++)s+=h/rpow[j]%9;
        if(s!=8)continue;
        for(int i=0;i<n_w;i++)for(int j=0;j<5;j++)M[h][i]+=h/rpow[j]%9*Y[j][i];
        for(int e=144;e<=1000;e++){
            int i=0;while(i<n_w&&M[h][i]>e)i++;
            tfloor[h][e]=i<n_w?w[i]:0;
        }
    }
    for(auto &v:all){
        for(int &p:v.pr)in>>p;
        for(int j=0;j<7;j++){
            int a[8];
            for(int t=0;t<8;t++)in>>a[t];
            v.lookup[j][0]=0;
            for(int i=1;i<256;i++)v.lookup[j][i]=v.lookup[j][i&(i-1)]^a[__builtin_ctz(i)];
        }
    }
    for(int x=0;x<2048;x++)in>>word[x];
    assert(in);
    for(int i=0,k=0;i<11;i++)for(int j=0;j<i;j++,k++){
        for(int x=0;x<2048;x++)block[k/8][1<<(k%8)][x]=(x>>i)&(x>>j)&1;
    }
    for(int j=0;j<7;j++)for(int i=1;i<256;i++)if(i&(i-1))
        for(int x=0;x<2048;x++)block[j][i][x]=block[j][i&-i][x]^block[j][i&(i-1)][x];
    setup();
}
template<int i> inline void fht(short *q){
    for(int k=0;k<2048;k+=2*i)for(int x=k;x<k+i;x++){
        int a=q[x],b=q[x+i];q[x]=a+b;q[x+i]=a-b;
    }
    if constexpr(i<1024)fht<2*i>(q);
}
int spec(U g,Step *s){
    alignas(64) short q[2048];
    auto a0=block[0][g&255],b=block[1][g>>8&255],c=block[2][g>>16&255],d=block[3][g>>24&255];
    auto e=block[4][g>>32&255],f=block[5][g>>40&255],j=block[6][g>>48&255];
    for(int x=0;x<2048;x++)q[x]=1-2*(word[x]^a0[x]^b[x]^c[x]^d[x]^e[x]^f[x]^j[x]);
    fht<1>(q);
    int hist[129]={},l=0;
    for(int v:q){assert(v%16==0); hist[abs(v)/16]++;}
    if(weight==672&&dim<11&&g<(1ULL<<45)&&hist[4]==1024&&hist[0]==1024){
        for(int b=0;b<=280;b+=2){
            int e=min(740-3*b,(5608-30*b)/9);
            if(e<minE)break;
            s[l++]={b,e};
        }
        return l;
    }
    int a=128,h=0,u=0;
    for(int d=minD;d<=1000;d+=2){
        while(u<1024+d/2){
            while(!hist[a])a--;
            hist[a]--;u++;h+=a;
        }
        int e=h/2-128-4*d;
        assert(e<=1000);
        if(e<minE)break;
        s[l++]={(4*d-4-7*weight/4)/3,e};
    }
    assert(l<300);return l;
}
#ifndef SCREEN_LIBRARY
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    if(argc==3){weight=atoi(argv[2]);assert(weight==664||weight==680||weight==696||weight==712);}
    initialize(argv[1]);
    assert(weight==672||dim==11);
    int totals[5]={};
    Step s[360];vector<int> mult(59049);vector<int> ids,codes(nc),idx(nc);
    U g;
    while(cin>>g){
        totals[0]++;
        int m=spec(g,s);
        if(!m)continue;
        totals[1]++;
        ids.clear();
        for(int j=0;j<nc;j++){
            int h=all[j].load(g);
            if(!mult[h]++)ids.push_back(h);
            codes[j]=h;idx[j]=j;
        }
        int hi=0,lo=0;
        for(int i=0;i<m;i++){
            int sum=0,mx=0,b=s[i].b,e=s[i].e;
            for(int h:ids){
                int a=tfloor[h][e];mx=max(mx,a);sum+=mult[h]*a;
            }
            if(mx<=b&&sum<=inc*b){hi=e;break;}
        }
        for(int h:ids)mult[h]=0;
        if(!hi)continue;
        totals[2]++;
        sort(idx.begin(),idx.end(),[&](int i,int j){return codes[i]>codes[j];});
        for(int j:idx){lo=max(lo,evalcut(all[j].p));if(lo>hi)break;}
        if(lo>hi)continue;
        totals[3]++;
        cout<<g<<' '<<hi<<' '<<lo<<'\n';
    }
    cerr<<"stages "<<totals[0]<<" "<<totals[1]<<" "<<totals[2]<<" "<<totals[3]<<endl;
    return 0;
}
#endif
