#include <bits/stdc++.h>
using namespace std;

using Block=array<short,256>;
template<int d>
inline __attribute__((always_inline)) void transform(Block &h){
    for(int i=0;i<256;i+=2*d)for(int j=0;j<d;j++){
        int x=h[i+j], y=h[i+d+j];
        h[i+j]=x+y;h[i+d+j]=x-y;
    }
    if constexpr(d>1)transform<d/2>(h);
}
Block sign(int v){
    Block b;
    for(int i=0;i<256;i++)b[i]=(i&v)==v?-1:1;
    return b;
}
void mul(Block &h,const Block &g){for(int i=0;i<256;i++)h[i]*=g[i];}
using L=uint64_t;
using Mat=array<L,36>;
Mat current;
L word=0;
int base;
vector<L> bits[36],freebits;
long long countv;
map<int,long long> hist;

int n,lim;
using Big=__uint128_t;
struct Col{ Big v[10]={}; };
Col initial,change[36];
int wmin,target;
Block first,second;
Block rows[36];int qv[36];

int best;
const set<int> coupled={17,22,23,39,48,49,50,84};
Big det[10];
int dim(Col &b){
    int r=0;
    for(auto v:b.v){
        for(int j=0;j<r;j++)v=min(v,v^det[j]);
        if(v)det[r++]=v;
    }
    return r;
}
void setup(int id){
    string l;
    ifstream file("aux");
    int k;
    for(int j=0;j<=id;j++)getline(file,l);
    istringstream dat(l);
    dat>>k>>wmin;
    assert(k==id);
    int excess=coupled.count(id)?(id==49?40:32):0;
    target=(106240-112*(5*wmin+excess))/3;
    first.fill(1);second=first;
    int m;
    dat>>m;
    for(int i=0;i<m;i++){
        int v;dat>>v;
        if(v<256)mul(first,sign(v));
        mul(second,sign(v&255));
    }
    for(int j=-1;j<36;j++)for(int i=0;i<10;i++){
        L a,b;dat>>a>>b;
        (j<0?initial:change[j]).v[i]=a|(Big(b)<<64);
    }
    assert(dat);
}
void test(L q,int r){
    Col b=initial;
    for(L x=q;x;x&=x-1){
        auto &g=change[__builtin_ctzll(x)];
        for(int i=0;i<10;i++)b.v[i]^=g.v[i];
    }
    int p=r+max(base,2*dim(b));
    if(224*p>best)return;
    Block a=first,c=second;
    for(L x=q;x;x&=x-1){
        int j=__builtin_ctzll(x);
        if(qv[j]<256)mul(a,rows[j]);
        mul(c,rows[j]);
    }
    transform<128>(a);transform<128>(c);
    int peak=0;
    for(int j=0;j<256;j++)peak=max(peak,abs(a[j])+abs(c[j]));
    int lb=max(224*p,192*p+4*(18*peak-1024));
    if(lb>best)return;
    int histo[513]={};
    for(int j=0;j<256;j++){
        histo[abs(a[j]+c[j])]++;
        histo[abs(a[j]-c[j])]++;
    }
    int extra[5]={};
    for(int j=0;j<=peak;j+=8)if(histo[j]){
        for(int k=0;k<5;k++){
            int t=(16+k)*j;
            int dx=t-256*min(4,(t+128)/256);
            extra[k]+=histo[j]*dx*dx;
        }
    }
    for(int k=0;k<5;k++){
        int v=16+k;
        int den=256*(v-2);
        lb=max(lb,(extra[k]+512*(96*v*p-512*(v-18)*(v-18))+den-1)/den);
    }
    lb=(lb+127)/128*128;
    if(lb>best)return;
    if(lb<best){
        hist.clear();best=lb;lim=min(lim,best/224-base);
    }
    hist[peak]++;
}

vector<Mat> gens[36];
long long visited;
int rankto(int k){
    L b[36]={},m=(1ull<<k)-1;
    int r=0;
    for(int i=0;i<k;i++){
        L z=current[i]&m;
        while(z){
            int j=__builtin_ctzll(z);
            if(!b[j]){b[j]=z;r++;break;}
            z^=b[j];
        }
    }return r;
}
void search(int i){
    int stop=i+1;
    while(stop<n&&gens[stop].empty())stop++;
    int C=1<<gens[i].size();
    for(int a=0;a<C;a++){
        if(a){
            auto& g=gens[i][__builtin_ctz(a)];
            for(int k=0;k<n;k++)current[k]^=g[k];
            word^=bits[i][__builtin_ctz(a)];
        }
        visited++;
        int r=rankto(stop);
        if(r>lim)continue;
        if(stop==n){
            L u=word;
            for(unsigned j=0;j<(1u<<freebits.size());j++){
                if(j)u^=freebits[__builtin_ctz(j)];
                test(u,r);
            }
            countv+=1u<<freebits.size();
        }
        else search(stop);
    }
    if(C>1)word^=bits[i].back();
    if(C>1)for(int z=0;z<n;z++)current[z]^=gens[i].back()[z];
}
void verify(istream &cin){
    int i,k,r;
    int verified=0;
    int ix=0;
    for(int j=0;j<512;j++)if(__builtin_popcount(j)==2){
        rows[ix]=sign(j&255);qv[ix++]=j;
    }
    while(cin>>i>>n>>k>>r>>base){
        setup(i);best=target;int cols[36];
        for(int z=0;z<k;z++)cin>>cols[z];
        for(auto &v:bits)v.clear();
        freebits.clear();hist.clear();countv=0;
        for(auto &g:gens)g.clear();
        for(int x=0;x<n;x++)cin>>current[x];

        for(int j=0;j<k;j++){
            Mat b={}; L v=1ull<<cols[j];
            for(int x=0;x<n;x++)cin>>b[x];
            for(int x=0;x<n;x++){
                for(int y=0;y<(int)gens[x].size();y++){
                    auto &g=gens[x][y];
                    if(b[x]&(g[x]&-g[x])){
                        for(int a=0;a<n;a++)b[a]^=g[a];
                        v^=bits[x][y];
                    }
                }
                if(b[x]&((1ull<<x)-1)){gens[x].push_back(b);bits[x].push_back(v);v=0;break;}
            }
            if(v)freebits.push_back(v);
        }
        visited=0;lim=min(r,target/224-base);
        if(lim>=0)search(0);
        assert(hist.empty()&&!word);
        verified++;
        cout<<"Class "<<i<<" excludes active energy at most "<<target<<".\n";
    }
    assert(verified==44);
}
void joint(){
    int i,k,r;
    ifstream triples("joint");
    set<int> seen;
    set<L> hits;

    int delta,len;
    while(triples>>i>>delta>>len){
        setup(i);target=(106240-560*wmin)/3;
        L q;
        int c;
        ifstream mx("qm");
        string line;
        while(getline(mx,line)){
            istringstream in(line);
            int j;in>>j;if(j!=i)continue;
            in>>n>>k>>r>>base;
            int cols[36];
            for(int z=0;z<k;z++)in>>cols[z];
            Mat t[36]={},g;
            for(int y=0;y<n;y++)in>>g[y];
            for(int z=0;z<k;z++)for(int y=0;y<n;y++)in>>t[cols[z]][y];
            assert(in);
            int good=0;
            for(int a=0;a<len;a++){
                triples>>q>>c;assert(triples);
                current=g;
                L mask=0;
                for(int j=0;j<k;j++)mask|=1ull<<cols[j];
                assert(!(q&~mask));
                for(L x=q;x;x&=x-1){
                    int b=__builtin_ctzll(x);
                    for(int y=0;y<n;y++)current[y]^=t[b][y];
                }
                best=target;hist.clear();
                test(q,rankto(n));
                if(hist.size()&&best*3+112*(5*wmin+c)<=106240){
                    assert(i==49&&c==32&&best==4096);
                    hits.insert(q);
                    good++;
                }
            }
            assert(delta==(i==49?32:24));
            seen.insert(i);
            cout<<"Class "<<i<<" joint corrections "<<len<<" remaining "<<good<<endl;
            break;
        }
    }
    assert(seen==coupled);
    assert(hits==set<L>({138510359,675381255,675381271}));
}
int main(){
    ifstream data("qm");
    assert(data);
    verify(data);
    joint();
}
