#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
// Construct words with the exact residue by switching disjoint affine flats.
// Input lines have a model identifier, translation and translated monomials.
using Vec = array<int,4096>;
using Cost = int64_t;
uint64_t state=704;
unsigned draw(unsigned n) {
    state^=state<<13; state^=state>>7; state^=state<<17;
    return state % n;
}
void walsh(Vec& v) {
    for (int d=1;d<4096;d*=2)
        for (int i=0;i<4096;i+=d*2)
            for (int j=i;j<i+d;j++){
                int x=v[j], y=v[j+d];
                v[j]=x+y; v[j+d]=x-y;
            }
}
struct Flat { int axes, offset; };
struct Switch { Flat flat; Vec delta; };
template<class F> void each(Flat s, F op){
    for(int x=s.axes;;x=(x-1)&s.axes){
        op(x|s.offset);
        if(!x) break;
    }
}
void match(vector<int>& list, int left, vector<int> pairs, vector<vector<int>>& out){
    if(!left){out.push_back(pairs);return;}
    int a=left&-left;
    for(int bits=left^a;bits;bits&=bits-1){
        int p=a|(bits&-bits);
        if(any_of(list.begin(),list.end(),[p](int x){return (x&p)==p;})) continue;
        pairs.push_back(p);
        match(list,left^p,pairs,out);
        pairs.pop_back();
    }
}
void run(const string& name, int shift, vector<int> terms){
    vector<vector<int>> pairings;
    match(terms,4095,{},pairings);
    assert(!pairings.empty());
    terms.push_back(2048);
    int best=4096;
    Cost record=INT64_MAX;
    string cert;
    int checked=0;
    static int model=0;
    const int starts=(model++<29)?48:2;
    for(int trial=0;trial<starts;trial++){
        auto pairs=pairings[draw(pairings.size())];
        int base=0;
        for(int p:pairs)base|=(p&2048)?2048:(draw(2)?(p&-p):p^(p&-p));
        int a=base&-base,b=(base^a)&-(base^a);
        int c=(base^a^b)&-(base^a^b),d=(base^a^b^c)&-(base^a^b^c);
        Vec B, used, W;
        for(int x=0;x<4096;x++){
            int s=1;
            for(int p:pairs)if((x&p)==p)s=-s;
            B[x]=s;
            used[x]=!(x&~base);
            W[x]=used[x] ? (((!!(x&a) && !!(x&b)) ^ (!!(x&c) && !!(x&d)) ^ !!(x&2048))?-1:1):s;
        }
        walsh(W);
        vector<Switch> switches(terms.size());
        vector<int> order(terms.size());
        iota(order.begin(),order.end(),0);
        for(int pass=0;pass<5;pass++){
            for(unsigned i=1;i<order.size();i++)swap(order[i],order[draw(i+1)]);
            for(int k:order){
                int m=terms[k], fixed=0;
                vector<int> freePairs;
                for(int p:pairs)if(m&p)fixed|=p^(p&m);else freePairs.push_back(p);
                auto change=[&](int add){
                    each(switches[k].flat,[&](int x){used[x]+=add;});
                    for(int i=0;i<4096;i++)W[i]+=add*switches[k].delta[i];
                };
                if(pass)change(-1);
                Cost lowest=INT64_MAX;
                for(int j=pass?-1:0;j<12||lowest==INT64_MAX;j++){
                    assert(j<2000);
                    Switch s;
                    if(j==-1)s=switches[k];
                    else{
                        int axes=m;
                        int count=m==2048?1:3-__builtin_popcount(m);
                        for(int i=0;i<count;i++){
                            swap(freePairs[i],freePairs[i+draw(freePairs.size()-i)]);
                            axes|=freePairs[i];
                        }
                        s.flat={axes,fixed|(int(draw(4096))&~(axes|m|fixed))};
                        bool clash=false;
                        each(s.flat,[&](int x){clash|=used[x];});
                        if(clash)continue;
                        s.delta.fill(0);
                        each(s.flat,[&](int x){s.delta[x]=-2*B[x];});
                        walsh(s.delta);
                        assert(!s.delta[0]);
                    }
                    Cost score=0;
                    int peak=0;
                    for(int i=0;i<4096;i++){
                        int v=abs(W[i]+s.delta[i]);
                        peak=max(peak,v);
                        Cost q=max(0,v-72)/8;
                        score+=q*q*q*q;
                    }
                    if(score<lowest){lowest=score;switches[k]=s;}
                    if(!pass)continue;
                    ++checked;
                    if(peak<best||(peak==best&&score<record)){
                        best=peak;record=score;
                        ostringstream os;
                        os<<base;
                        for(int p:pairs)os<<' '<<p;
                        for(int h=0;h<int(terms.size());h++){
                            Flat f=h==k?s.flat:switches[h].flat;
                            os<<' '<<f.axes<<' '<<f.offset;
                        }
                        cert=os.str();
                    }
                }
                change(1);
            }
        }
    }
    cout<<name<<' '<<shift<<' '<<checked<<' '<<best<<' '<<cert<<endl;
}
int main(){
    string line;
    while(getline(cin,line)){
        istringstream row(line);
        string tag; int shift;
        row>>tag>>shift;
        vector<int> terms;
        for(int m;row>>m;)terms.push_back(m);
        run(tag,shift,terms);
    }
}
