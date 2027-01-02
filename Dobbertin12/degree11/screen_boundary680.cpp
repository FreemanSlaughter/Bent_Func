// Weight-696 boundary. Threshold sums and cached pair test, see boundary680.md.
#define SCREEN_LIBRARY
#include "screen_t672.cpp"
int fastspec(U g,Step *s) {
    alignas(64) short q[2048];
    auto a0=block[0][g&255],b=block[1][g>>8&255],c=block[2][g>>16&255],d=block[3][g>>24&255];
    auto e=block[4][g>>32&255],f=block[5][g>>40&255],j=block[6][g>>48&255];
    for(int x=0;x<2048;x++)q[x]=1-2*(word[x]^a0[x]^b[x]^c[x]^d[x]^e[x]^f[x]^j[x]);
    fht<1>(q);
    // For k>1024 at most 1024 entries reach 4 by Parseval. Test t=0,1,2,3.
    short h0=0,h1=0,h2=0,h3=0;
    for (int i=0;i<2048;++i) {
        short a=short(abs(q[i])>>4);
        h0+=a;h1+=max(short(a-1),short(0));h2+=max(short(a-2),short(0));h3+=max(short(a-3),short(0));
    }
    int l=0;
    for(int d=minD;d<=1000;d+=2) {
        int k=1024+d/2;
        int h=min(min(int(h0),h1+k),min(h2+2*k,h3+3*k));
        int e=h/2-128-4*d;
        assert(e<=1000);
        if(e<minE)break;
        s[l++]={(4*d-4-7*weight/4)/3,e};
    }
    return l;
}
#ifndef THRESHOLD_LIBRARY
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    weight=696;initialize(argv[1]);
    assert(nc==13&&dim==11);
    int totals[4]={};
    Step s[360];vector<int> mult(59049);vector<int> ids,codes(nc),idx(nc);
    vector<vector<pair<unsigned,int>>> memo(nc,vector<pair<unsigned,int>>(1<<16));
    U g;
    while(cin>>g){
        totals[0]++;
        int m=fastspec(g,s);
        if (totals[0]%100000 == 1) {
            Step reference[360];
            assert(spec(g, reference)==m);
            for(int i=0;i<m;i++) assert(reference[i].b==s[i].b && reference[i].e==s[i].e);
        }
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
        for(int j:idx){
            // In a fixed cut every p[i] changes by the same quadratic polar.
            // Check the entire first polar before reusing a cached result.
            unsigned key=1+all[j].p[0];auto &v=memo[j][(key*2654435761U)>>16];
            if(v.first!=key) {v={key,evalcut(all[j].p)};}
            lo=max(lo,v.second);if(lo>hi)break;
        }
        if(lo>hi)continue;
        totals[3]++;
        cout<<g<<' '<<hi<<' '<<lo<<'\n';
    }
    cerr<<"stages "<<totals[0]<<" "<<totals[1]<<" "<<totals[2]<<" "<<totals[3]<<endl;
}
#endif
