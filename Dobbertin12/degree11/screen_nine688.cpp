// Nine-dimensional cores at 688. Compare three of the cuts first.
// Start the transforms on the 512-point quotient.
#define THRESHOLD_LIBRARY
#include "screen_boundary680.cpp"

template<int i> inline void small(short *q){
    for(int k=0;k<512;k+=2*i)for(int x=k;x<k+i;x++){
        int a=q[x],b=q[x+i];q[x]=a+b;q[x+i]=a-b;
    }
    if constexpr(i<256)small<2*i>(q);
}
int shortspec(U g,Step *s){
    int x=(g>>36)&511,y=(g>>45)&511,z=g>>54;
    if(!(x|y|z))return 0;
    alignas(64) short q[512];
    for(int i=0;i<512;i++)q[i]=1-2*(word[i]^block[0][g&255][i]^block[1][(g>>8)&255][i]
               ^block[2][(g>>16)&255][i]^block[3][(g>>24)&255][i]^block[4][(g>>32)&15][i]);
    small<1>(q);
    int l=0;
    if(x&&!y&&!z){
        // Sum and difference of two shifted transforms, doubled.
        int total=0;
        for(int i=0;i<512;i++)total+=abs(int(q[i])+q[i^x])+abs(int(q[i])-q[i^x]);
        int start=total/16-128-4*minD;
        for(int e=start,d=minD;e>=minE;d+=2,e-=8)s[l++]={(4*d-1208)/3,e};
        return l;
    }
    short h0=0,h1=0,h2=0,h3=0;
    if(z){
        assert(!x&&!y);
        for(int i=0;i<512;i++){
            short a=abs(q[i])>>3;
            h0+=4*a;h1+=4*max(a-1,0);h2+=4*max(a-2,0);h3+=4*max(a-3,0);
        }
    }else{
        assert(x&&y&&x!=y);
        for(int i=0;i<512;i++)for(int sign:{-1,1})for(int b:{-1,1}){
            int a=abs(q[i]+sign*q[i^x]+b*(q[i^y]+sign*q[i^x^y]))>>4;
            h0+=a;h1+=max(a-1,0);h2+=max(a-2,0);h3+=max(a-3,0);
        }
    }
    for(int d=minD;d<=1000;d+=2){
        int k=1024+d/2;
        int e=min({int(h0),h1+k,h2+2*k,h3+3*k})/2-128-4*d;
        if(e<minE)break;
        s[l++]={(4*d-1208)/3,e};
    }
    return l;
}
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==2);
    weight=688;initialize(argv[1]);
    assert(dim==9 && nc>=3 && minD==306);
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
        int m=shortspec(g,s);
        if(total%100000==1 || !(total%65537)){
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
