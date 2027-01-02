// Check both possible types of K in the four-pair model. See net696.md.
#include "joint656hi.cpp"
int main(){
    assert(setup()==200787);
    int pol,b,e,lo,entries=0,largest=0;
    U gmask;
    string ranks;
    map<int,int> volumes,zero;
    while(cin>>pol>>gmask>>b>>e>>lo>>ranks){
        ++entries;
        int r[8],sig[10];
        L g[8];
        for(int i=0;i<8;i++){
            int p=pol^((i&1)?1:0)^((i&2)?32:0)^((i&4)?16384:0)
                     ^(__builtin_parity(i)?134217728:0);
            g[i]=divsq(p);
            r[i]=half(p);
            assert(r[i]==ranks.at(i)-'0');
        }
        largest=max(largest,b);
        if(b>=18 && signature(0,g,r,e,sig,0)) zero[pol]=max(zero[pol],e);
        if(b>=36 && e>volumes[pol]){
            assert(b<44);
            volumes[pol]=e;
            for(auto v:vols) assert(!signature(v,g,r,e,sig,0));
        }
    }
    assert(cin.eof() && entries==161 && largest==43);
    assert((volumes==map<int,int>{{33024,499},{33026,525},{688450,571}}));
    assert((zero==map<int,int>{{134217728,431},{134217730,491}}));
    for(auto [p,E]:volumes) cout<<p<<" cap "<<E<<" volumes left 0\n";
    for(auto [p,E]:zero) cout<<p<<" cap "<<E<<" needs cubic comparison\n";
}
