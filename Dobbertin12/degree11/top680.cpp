// A screen on the cubic part only. Test all odd phases against the odd costs.
// No even-word section or incidence assumptions enter here. See top680.md.
#define THRESHOLD_LIBRARY
#include "screen_boundary680.cpp"

int main(int argc, char **argv){
    assert(argc==3);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    initialize(argv[1]);
    weight=atoi(argv[2]);
    assert(dim==11 && (nc==49 || nc==13 || nc==1) && minE==240);
    int b=(nc==1?10:6);
    minD=2*((7*weight+16+12*b+31)/32);
    vector<vector<pair<unsigned,int>>> memo(nc,vector<pair<unsigned,int>>(1<<16));
    vector<int> idx(nc),codes(nc);
    Step s[360];
    U g;
    map<array<int,8>,int> tests;
    int total=0,pass=0;
    while(cin>>g){
        total++;
        int m=fastspec(g,s);
        if(total%100000==1){
            Step ref[360];
            assert(spec(g,ref)==m);
            if(m)assert(ref[0].e==s[0].e);
        }
        if(!m)continue;
        int pivot=0;
        for(int j=0;j<nc;j++){
            codes[j]=all[j].load(g);
            idx[j]=j;
            if(codes[j]/729%9>codes[pivot]/729%9)pivot=j;
        }
        int cap=s[0].e;
        sort(idx.begin(),idx.end(),[&](int i,int j){return codes[i]>codes[j];});
        for(int j:idx){
            unsigned key=1+all[j].p[0];
            auto &v=memo[j][(key*2654435761U)>>16];
            if(v.first!=key)v={key,evalcut(all[j].p)};
            if(v.second>cap){cap=-1;break;}
        }
        if(cap<0)continue;
        pass++;
        array<int,8> p;
        copy_n(all[pivot].p,8,p.begin());
        tests[p]=max(tests[p],cap);
    }
    assert(cin.eof());
    int mx=0;
    for(auto &[p,cap]:tests){
        mx=max(mx,cap);
        cout<<cap;
        for(int v:p)cout<<" "<<v;
        cout<<"\n";
    }
    cerr<<total<<" "<<pass<<" "<<tests.size()<<" "<<mx<<"\n";
}
