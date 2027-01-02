// Additional fibre bounds for boundary models. See boundary_ff704.md.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using U = __uint128_t;
int pc(int n){return __builtin_popcount(n);}
struct Row {
    // 240 coefficient bits and one right-hand side, at most.
    U a=0,b=0;
    void flip(int j){
        if(j>=128)b^=U(1)<<(j-128);
        else a^=U(1)<<j;
    }
    int lead() const {
        if(a)return uint64_t(a)?__builtin_ctzll(a):64+__builtin_ctzll(a>>64);
        if(b)return uint64_t(b)?128+__builtin_ctzll(b):192+__builtin_ctzll(b>>64);
        return 256;
    }
    void add(Row x){a^=x.a;b^=x.b;}
};
int f[32],order[32],pop[2048],label[2048];
vector<Row> equations[32];
Row base[256];
int piv[256],n,nvar,degree,nodes,budget,removable,covered,leaves,fulltests;
unsigned zeroMask,emptyMask;
vector<unsigned> sections;
int cost(unsigned bits){return pc(bits)+pc(bits&zeroMask);}

// At a leaf where the minimum costs use up the budget, impose B=0
// on the entire inactive portion of each label outside the selected set.
// The unknowns are the coefficients of the degree <= 4 correction to R(T).
struct LongRow {
    uint64_t a[9]={};
    void set(int j){a[j/64]|=uint64_t(1)<<(j%64);}
    int lead()const{
        for(int i=0;i<9;i++)if(a[i])return i*64+__builtin_ctzll(a[i]);
        return 576;
    }
    void add(const LongRow& v){for(int i=0;i<9;i++)a[i]^=v.a[i];}
};
int cols;
vector<LongRow> big[32];
void buildBig(){
    vector<int> terms;
    for(int i=0;i<2048;i++)if(pc(i)<=4)terms.push_back(i);
    cols=terms.size();assert(cols==562);
    for(auto &rows:big)rows.clear();
    for(int v=0;v<2048;v++)if(!(pop[v]&1)){
        LongRow row;
        for(int i=0;i<cols;i++)if((v&terms[i])==terms[i])row.set(i);
        if(pop[v]&2)row.set(cols);
        big[label[v]].push_back(row);
    }
}
bool fullPossible(unsigned mask){
    ++fulltests;
    LongRow basis[563]={};
    for(int x=0;x<32;x++)if(!(mask>>x&1)){
        for(auto v:big[x]){
            int i;
            while((i=v.lead())<=cols){
                if(i==cols)return false;
                if(basis[i].lead()>cols){basis[i]=v;break;}
                v.add(basis[i]);
            }
        }
    }
    return true;
}
bool hits(unsigned mask){
    for(auto h:sections)if(!(h&mask))return false;
    return true;
}
bool leaf(unsigned mask,int left){
    ++leaves;
    // With under four units left, an additional nonempty fibre can only be
    // one proper hyperplane, and then only when we have at least two units.
    if(left<4&&!hits(mask)){
        bool can=false;
        if(left>=2)for(int x=0;x<32;x++)
            if(f[x]&&hits(mask|(1u<<x)))can=true;
        if(!can){++covered;return false;}
    }
    // Each selected label really must have a nonzero leading coefficient.
    for(unsigned z=mask;z;z&=z-1){
        int x=__builtin_ctz(z);
        bool nonzero=false;
        for(auto v:equations[x]){
            int a;
            while((a=v.lead())<nvar&&base[a].lead()!=256)v.add(base[a]);
            if(a<256){nonzero=true;break;}
        }
        if(!nonzero){++removable;return false;}
    }
    if(left<2&&!fullPossible(mask))return false;
    return true;
}
bool possible(int depth,int left,unsigned mask){
    ++nodes;
    if(depth==32)return leaf(mask,left);
    int saved=n,x=order[depth];
    if((emptyMask >> x)&1)return possible(depth+1,left,mask);
    bool ok=true;
    for(Row v:equations[x]){
        int a;
        while((a=v.lead())!=256){
            if(a==nvar){ok=false;break;}
            if(base[a].lead()!=256)v.add(base[a]);
            else{base[a]=v;piv[n++]=a;break;}
        }
        if(!ok||(degree==3&&n==nvar)){ok=false;break;}
    }
    if(ok&&possible(depth+1,left,mask))return true;
    while(n>saved)base[piv[--n]]=Row{};
    int pay=f[x]?1:2;
    if(pay>left)return false;
    mask|=1u<<x;
    for(auto h:sections)if(cost(mask&~h)+(degree==3?4:2)>budget)return false;
    return possible(depth+1,left-pay,mask);
}
void test(int d,int cap){
    removable=covered=fulltests=leaves=0; budget=cap;
    degree=d;
    vector<int>A,B;
    for(int i=0;i<64;i++)if(pc(i)==d)A.push_back(i);
    for(int i=0;i<32;i++)if(pc(i)<=4-d)B.push_back(i);
    nvar=A.size()*B.size();
    assert(nvar==(d==3?120:240));
    n=nodes=0;fill(base,base+256,Row{});
    for(int x=0;x<32;x++){
        equations[x].clear();
        for(int j=0;j<64;j++)if(pc(j)==d+bool(f[x])){
            // Wedge with f[x] on a proper hyperplane. Otherwise use the identity.
            Row q;
            for(unsigned a=0;a<A.size();a++)if((!f[x]&&A[a]==j)||
                (f[x]&&(j&A[a])==A[a]&&((j^A[a])&f[x]))){
                for(unsigned b=0;b<B.size();b++)if((x&B[b])==B[b])
                    q.flip(a*B.size()+b);
                if(d==2&&(A[a]&f[x])==A[a])q.flip(nvar);
            }
            equations[x].push_back(q);
        }
    }
    assert(!possible(0,budget,0));
    cout<<"degree "<<degree<<", "<<nvar<<" coefficients, budget "<<budget
        <<", "<<nodes<<" nodes, leaves "<<leaves<<", incidence "<<covered<<", redundant "<<removable<<", full "<<fulltests<<", no solution\n";
}
void verify(vector<int> terms,string name,int weight,int goal){
    fill(pop,pop+2048,0);
    for(int m:terms){
        assert(m>=0&&m<2048&&pc(m)<=3&&pc(m&500)<=1);
        for(int v=0;v<2048;v++)pop[v]+=(v&m)==m;
    }
    zeroMask=emptyMask=0;
    for(int x=0;x<32;x++){
        int a=(x&3)+2*(x&4)+64*(x&24);
        int offset=pop[a]&1;
        f[x]=0;
        for(int i=0;i<6;i++)
            f[x]|=((pop[a|(i?8<<i:4)]&1)^offset)<<i;
        if(!f[x]){
            if(offset)emptyMask|=1u<<x;
            else zeroMask|=1u<<x;
        }
        for(int y=0;y<64;y++){
            int v=a+4*(y&1)+8*(y&62);
            label[v]=x;
            assert((pop[v]&1)==(offset^__builtin_parity(y&f[x])));
        }
    }
    int full=pc(zeroMask), empty=pc(emptyMask), half=32-full-empty;
    assert(64*empty+32*half==weight);
    int hits=0;
    for(int a=1;a<64;a++)for(int b=a+1;b<64;b++){
        int v=0;
        for(int z:f)if(z&&!(pc(z&a)%2)&&!(pc(z&b)%2))v++;
        hits=max(hits,v);
    }
    assert(4*full+2*(half-hits)>=goal);
    if(weight==704)assert(full==10&&hits==10);
    sections.clear();
    for(int a=1;a<32;a++)for(int b=a+1;b<32;b++)if((a^b)>b)
    for(int t=0;t<4;t++){
        int w=0;unsigned M=0;
        for(int x=0;x<32;x++)if(__builtin_parity(x&a)+2*__builtin_parity(x&b)==t){
            M|=1u<<x;
            if(f[x])w+=32;
            else if((emptyMask>>x)&1)w+=64;
        }
        if(w==64)sections.push_back(M);
    }
    if(weight==704)assert(!sections.empty());
    iota(order,order+32,0);
    stable_sort(order,order+32,[](int a,int b){return (!f[a])>(!f[b]);});
    buildBig();
    if(weight!=704)cout<<"w="<<weight<<", full "<<full<<", empty "<<empty<<", hits "<<hits<<", ";
    cout<<name<<", "<<sections.size()<<" minimum sections, goal "<<goal<<endl;
    test(3,(goal-1)/4);
    test(2,(goal-1)/8);
}
int main(){
    vector<int> cubic;
    for(int id=0;id<=312;id++){
        string line;assert(getline(cin,line));
        if(id!=102&&id!=177&&id!=181&&id!=265&&id!=312)continue;
        int goal=id==177?64:(id==181||id==312)?52:48;
        istringstream row(line);int d;
        row>>d;assert(d==11);
        vector<int> terms;
        for(int m;row>>m;){
            terms.push_back(m);
            if(id==177&&pc(m)==3)cubic.push_back(m);
        }
        verify(terms,"b"+to_string(id),704,goal);
    }
    // Keep the cubic part of b177, replace all its lower terms.
    auto extra=[&](uint64_t mask,int linear,int w){
        vector<int> terms=cubic;
        int j=0;
        for(int m=1;m<2048;m++)if(pc(m)==2){
            if((mask>>j)&1)terms.push_back(m);
            j++;
        }
        for(int m=1;m<2048;m*=2)if(linear&m)terms.push_back(m);
        verify(terms,"b177 mask "+to_string(mask),w,w==736?48:32);
    };
    extra(13194141640704,0,736);
    extra(2097152,0,736);
    extra(137438953488,2,768);
    extra(2106370,0,768);
}
