// c++ -std=c++17 -O3 check_left6.cpp && ./a.out
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;

bool triangle(int u,int v,int w) {
    return abs(u-v)<=w && w<=u+v;
}
bool counts(int u,int v,int w,int n) {
    return triangle(u,v,w) && u+v+w<=2*n;
}

// All possible pairs of inactive and active counts of a scalar of half-rank i.
// The second half-rank k is for its sum with T.
set<array<int,2>> scalar(int i) {
    set<array<int,2>> output;
    for(int k=3-i;k<=3;k++) for(int s=-1;s<=1;s++) for(int t=-1;t<=1;t++) {
        if(i+k==3 && s*t>0) continue;
        int weight=32-s*(32>>i), gap=4+t*(32>>k);
        int n=(weight-gap)/2, q=(weight+gap)/2;
        if(n>=0 && n<=28 && q>=0 && q<=36) output.insert({n,q});
    }
    return output;
}

struct Row {
    int d,e,h,k;
    int cost() const {return 2*d+h;}
};
vector<Row> paired(int i,int t) {
    vector<Row> rows;
    auto U=scalar(i);
    int t1=t==0?0:t==28?36:32-t;
    for(auto [d,e]:U) for(auto [h,k]:U)
        if(counts(d,h,t,28) && counts(e,k,t1,36)) rows.push_back({d,e,h,k});
    sort(rows.begin(),rows.end(),[](Row a,Row b){return a.cost()<b.cost();});
    return rows;
}

int main() {
    using Result=array<int,10>;
    set<Result> survivors;
    // J class, F class, three counts for F, minimum J in eighths.
    // Class numbers 0,1,2 denote 0A, AA and 0AAA with common left factor.
    // 3,4 denote 0A and AA with common right factor.
    for (auto [J,F,t,u,v,baseline] : vector<array<int,6>>{
        {0,1,12,16,28,132},
        {1,0,12,12,0,152},{1,0,16,16,0,152},
        {2,2,12,12,12,136},{2,2,12,12,16,136},
        {2,2,12,16,16,136},{2,2,16,16,16,136},
        {3,4,28,28,0,132},
        {4,3,12,12,0,144},{4,3,16,16,0,144}
    }) {
        for(int a=0;a<=3;a++) for(int b=0;b<=3;b++) for(int c=0;c<=3;c++) {
            if(!triangle(a,b,c)) continue;
            auto minJ=[](int i,int w){return i?3*(32-(32>>i)):w;};
            int w=J==4?64:32;
            int j=max(baseline,64+(minJ(a,w)+minJ(b,w)+minJ(c,J==2?32:J==1?64:0))/2);
            if(J==4) j=max(j,128+32-(32>>max({a,b,c})));
            int room=(361*4-7*j-196)/7;
            auto A=paired(a,t),B=paired(b,u),C=paired(c,v);
            for(auto x:A) for(auto y:B) {
                int base=x.cost()+y.cost();
                if(base>2*room) break;
                for(auto z:C) {
                    if(base+z.cost()>2*room) break;
                    if(!counts(x.d,y.d,z.d,28)||!counts(x.e,y.e,z.e,36)||
                       !counts(x.h,y.h,z.h,28)||!counts(x.k,y.k,z.k,36)) continue;
                    int d=(x.d+y.d+z.d)/2,e=(x.e+y.e+z.e)/2;
                    int h=(x.h+y.h+z.h)/2,k=(x.k+y.k+z.k)/2;
                    int q=k-min({x.k,y.k,z.k});
                    int slack=361*4-7*j-196-7*(2*d+h)-5*(36-k)-6*(36-q);
                    if(slack<0) continue;
                    survivors.insert({J,a,b,c,d,e,h,k,q,slack});
                }
            }
        }
    }
    for(auto s:survivors) {
        for(size_t i=0;i<s.size();i++) cout<<(i ? " " : "")<<s[i];
        cout<<"\n";
    }
    const set<Result> expected={
        {0,0,0,0,0,0,28,36,20,32},
        {0,1,1,0,4,12,28,36,28,24},
        {0,1,1,0,6,10,28,36,30,8},
        {3,0,0,0,0,0,28,36,36,128},
        {3,0,1,1,4,12,28,36,24,0},
        {3,1,0,1,4,12,28,36,24,0}
    };
    assert(survivors==expected);
}
