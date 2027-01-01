// Compare all 49 primary cuts, doing a few inexpensive probes first.
// Threshold sums are checked against the original histogram sort.
#define THRESHOLD_LIBRARY
#include "screen_boundary680.cpp"

int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==2);
    weight=688;initialize(argv[1]);
    assert(nc==49);
    int total=0, spectral=0, pass=0;
    Step s[360];
    vector<int> mult(59049),ids,codes(nc),idx(nc);
    vector<vector<pair<unsigned,int>>> memo(nc,vector<pair<unsigned,int>>(1<<16));
    auto pair_bound=[&](int j){
        // Every polar on this cut changes by the same additive mask.
        // Reuse a result only after checking the entire first polar.
        unsigned key=1+all[j].p[0];
        auto &v=memo[j][(key*2654435761U)>>16];
        if(v.first!=key) v={key,evalcut(all[j].p)};
        return v.second;
    };
    U g;
    while(cin>>g){
        total++;
        int m=fastspec(g,s);
        if(total%100000==1){
            Step reference[360];
            assert(spec(g,reference)==m);
            for(int i=0;i<m;i++)assert(reference[i].b==s[i].b&&reference[i].e==s[i].e);
        }
        if(!m)continue;
        spectral++;
        int lo=0;
        for(int j=0;j<3&&lo<=s[0].e;j++){
            all[j].load(g);
            lo=max(lo,pair_bound(j));
        }
        if(lo>s[0].e)continue;
        ids.clear();
        for(int j=0;j<nc;j++){
            int h=all[j].load(g);
            if(!mult[h]++)ids.push_back(h);
            codes[j]=h;idx[j]=j;
        }
        int hi=0;
        for(int i=0;i<m;i++){
            int sum=0,mx=0,b=s[i].b,e=s[i].e;
            if(e<lo)break;
            for(int h:ids){
                int a=tfloor[h][e];mx=max(mx,a);sum+=mult[h]*a;
            }
            if(mx<=b&&sum<=inc*b){hi=e;break;}
        }
        for(int h:ids)mult[h]=0;
        if(!hi)continue;
        sort(idx.begin(),idx.end(),[&](int i,int j){return codes[i]>codes[j];});
        for(int j:idx){
            lo=max(lo,pair_bound(j));
            if(lo>hi)break;
        }
        if(lo>hi)continue;
        pass++;
        cout<<g<<' '<<hi<<' '<<lo<<'\n';
    }
    cerr<<"stages "<<total<<" "<<spectral<<" "<<pass<<endl;
}
