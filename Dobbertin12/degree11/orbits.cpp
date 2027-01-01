// Exhaustive GL orbits of alternating trilinear forms through dimension nine.
#include <bits/stdc++.h>
using namespace std;
using U=unsigned __int128;
using L=uint64_t;
using V=unsigned;
int top(V a){return 31-__builtin_clz(a);}
int pc(V a){return __builtin_popcount(a);}
int low(V a){return __builtin_ctz(a);}
int c2(int n){return n*(n-1)/2;}
int c3(int n){return n*(n-1)*(n-2)/6;}
int triples[84],idx[512],np,nt;
string dec(U n){return n<10?to_string((int)n):dec(n/10)+to_string((int)(n%10));}
U gl(int n){U s=1;for(int i=0;i<n;i++)s*=(1<<n)-(1<<i);return s;}
struct Mat{
    unsigned short a[9]={1,2,4,8,16,32,64,128,256};
    V operator()(V x)const{V r=0;for(;x;x&=x-1)r^=a[low(x)];return r;}
    Mat operator*(const Mat& b)const{Mat m;for(int i=0;i<9;i++)m.a[i]=(*this)(b.a[i]);return m;}
    Mat inv()const{
        Mat m,t=*this;
        for(int i=0;i<9;i++){
            int j=i;while(j<9&&!(t.a[j]>>i&1))j++;assert(j<9);
            swap(t.a[i],t.a[j]);swap(m.a[i],m.a[j]);
            for(int k=0;k<9;k++)if(k!=i&&(t.a[k]>>i&1)){
                t.a[k]^=t.a[i]; m.a[k]^=m.a[i];}
        }
        return m;
    }
};
const Mat id;
struct Group{
    Mat tr[8][256],back[8][256];
    bool seen[8][256]={};
    vector<Mat> gens,small;
    int n,counts[8];
    Group(int k):n(k){for(int i=0;i<k;i++)seen[i][1<<i]=true,counts[i]=1;}
    bool add(Mat m,bool orig=false){
        Mat initial=m;
        for(int i=0;i<n;i++){
            int v=m.a[i];
            if(!seen[i][v]){
                tr[i][v]=m;back[i][v]=m.inv();
                seen[i][v]=true;counts[i]++;gens.push_back(m);
                if(orig)small.push_back(initial);
                return true;
            }
            if(v!=(1<<i))m=back[i][v]*m;
        }
        return false;
    }
    void close(){
        for(;;){
            int old=gens.size();
            for(int j=0;j<old;j++){
                auto m=gens[j];
                for(int i=0;i<n;i++){
                    for(int v=1;v<(1<<n);v++)if(seen[i][v])add(m*tr[i][v]);
                    if(m.a[i]!=(1<<i))break;
                }
            }
            if((int)gens.size()==old)break;
        }
    }
    L order(){L s=1;for(int i=0;i<n;i++)s*=counts[i];return s;}
    void insert(Mat m){if(add(m,true))close();}
};
V wedge(V x,V y){
    V w=0;
    for(;x;x&=x-1)for(V t=y&~(x&-x);t;t&=t-1)
        w^=1u<<idx[(x&-x)|(t&-t)];
    return w;
}
struct Tensor{
    int n; U bits;
    V ct[9]={};
    unsigned short vals[9][9]={};
    Tensor(int d,U b):n(d),bits(b){
        for(int i=0;i<c3(n);i++)if(b>>i&1){
            for(V t=triples[i];t;t&=t-1){
                V p=triples[i]^(t&-t);
                if(n<9)ct[low(t)]^=1u<<idx[p];
                vals[low(p)][top(p)]^=t&-t;
                vals[top(p)][low(p)]^=t&-t;
            }
        }
    }
    U apply(const Mat &m)const{
        U b=0;
        for(int j=1;j<n;j++)for(int i=0;i<j;i++){
            V z=0;
            for(V u=m.a[i];u;u&=u-1)
                for(V v=m.a[j];v;v&=v-1)
                    z^=vals[low(u)][low(v)];
            for(int k=j+1;k<n;k++)
                if(__builtin_parity(z&m.a[k]))b|=U(1)<<(c3(k)+c2(j)+i);
        }
        return b;
    }
};
struct Quot{
    V basis[36]={},lift[36]={},mask=0;
    vector<V> rad;
    void add(V x,V v){
        while(x){
            int i=top(x);
            if(!basis[i]){basis[i]=x;lift[i]=v;return;}
            x^=basis[i];v^=lift[i];
        }
        rad.push_back(v);
    }
    V reduce(V &x)const{
        V z=0;
        for(V y=x&~mask;y;y=x&~mask){
            int i=top(y);assert(basis[i]);x^=basis[i];z^=lift[i];
        }return z;
    }
    void init(const Tensor& t){
        for(int i=0;i<t.n;i++)add(t.ct[i],1u<<i);
        for(int i=0;i<c2(t.n);i++)if(!basis[i])mask|=1u<<i;
    }
};
V compress(V a,V m){
    V v=0,b=1;
    for(;m;m&=m-1,b<<=1)if(a&(m&-m))v|=b;
    return v;
}
V expand(V a,V m){
    V v=0;for(;m;m&=m-1,a>>=1)if(a&1)v|=m&-m;return v;
}
struct Act{
    V q[4][256]={},z[4][256]={};Mat m;
    Act(const Quot& qu,int n,const Mat& g):m(g){
        V coeff[36]={};
        for(int j=1;j<n;j++)for(int i=0;i<j;i++) {
            V w=wedge(g.a[i],g.a[j]);
            for(;w;w&=w-1)coeff[low(w)]^=1u<<(c2(j)+i);
        }
        for(V a=qu.mask,k=0;a;a&=a-1,k++){
            V v=coeff[low(a)],r=qu.reduce(v),b=k/8,c=1<<(k%8);
            v=compress(v,qu.mask);
            for(V i=0;i<c;i++)q[b][i+c]=q[b][i]^v,z[b][i+c]=z[b][i]^r;
        }
    }
    V next(V x)const{return q[0][x&255]^q[1][(x>>8)&255]^q[2][(x>>16)&255]^q[3][x>>24];}
    Mat step(V x,int n)const{
        Mat t=m;V v=z[0][x&255]^z[1][(x>>8)&255]^z[2][(x>>16)&255]^z[3][x>>24];
        t.a[n]^=m(v);return t;
    }
};
struct Ext{
    int n; U base; Quot qu;
    vector<Act> acts;
    vector<int> label;
    vector<Mat> back;
    Ext(int d,U b,const vector<Mat>& gens):n(d),base(b){
        if(n==8&&b==0)return;
        qu.init(Tensor(n,b));
        label.resize(1<<pc(qu.mask),-1);
        if(n<8)back.resize(label.size());
        for(auto& g:gens)acts.emplace_back(qu,n,g);
    }
    U form(V a)const{return base+(U(expand(a,qu.mask))<<c3(n));}
};
struct Flag{
    int parent;V seed,size;
    int label=-1;Mat back;
};
struct Rep{
    U bits,mass;
    vector<Mat> gen;
};
struct Level{
    int n;
    vector<Rep> reps;
    vector<Ext> parents;
    vector<Flag> flags;
    Level *prev;
    int locate(U b,Mat& r,bool complete=true)const{
        if(n<3)return 0;
        Mat m;
        int k=prev->locate(b&((U(1)<<c3(n-1))-1),m);
        if(n==9&&k==0)return -1;
        auto &p=parents[k];
        V u=b>>c3(n-1),v=0;
        for(int j=1;j<n-1;j++)for(int i=0;i<j;i++)
            if(__builtin_parity(u&wedge(m.a[i],m.a[j])))v|=1u<<(c2(j)+i);
        V z=p.qu.reduce(v);
        v=compress(v,p.qu.mask);
        int f=p.label[v];
        if(n<9){
            m.a[n-1]^=m(z);
            r=m*p.back[v];
            if(complete){r=r*flags[f].back;return flags[f].label;}
        }
        return f;
    }
    void build(Level *pr){
        prev=pr; n=pr?pr->n+1:2;
        if(n==2){Mat a,b;swap(a.a[0],a.a[1]);b.a[0]^=2;
            reps.push_back({0,1,{a,b}});return;}
        parents.reserve(pr->reps.size());
        vector<V> queue;
        for(int k=0;k<(int)pr->reps.size();k++){
            auto& base=pr->reps[k];
            parents.emplace_back(n-1,base.bits,base.gen);
            auto& p=parents.back();
            for(V a=0;a<p.label.size();a++)if(p.label[a]<0){
                int f=flags.size();
                p.label[a]=f; queue.clear();queue.push_back(a);
                for(size_t i=0;i<queue.size();i++){
                    V u=queue[i];
                    for(auto &g:p.acts){
                        V v=g.next(u);
                        if(p.label[v]>=0)continue;
                        p.label[v]=f;queue.push_back(v);
                        if(n<9)p.back[v]=g.step(u,n-1).inv()*p.back[u];
                    }
                }
                flags.push_back({k,a,(V)queue.size(),-1,id});
            }
        }
        U total=0;
        if(n==9)reps.push_back({0,1,{}}),total=1;
        for(int i=0;i<(int)flags.size();i++)if(flags[i].label<0){
            int ix=reps.size();
            auto& anchor=flags[i];auto& p=parents[anchor.parent];
            auto &base=pr->reps[anchor.parent];
            U b=p.form(anchor.seed);
            Tensor B(n,b);
            Group stabilizer(n<9?n:0);
            if(n<9){
                L target=L(gl(n-1)/base.mass/anchor.size)<<p.qu.rad.size();
                for(V z:p.qu.rad){Mat m;m.a[n-1]^=z;stabilizer.insert(m);}
                for(V a=0;a<p.label.size()&&stabilizer.order()<target;a++)if(p.label[a]==i){
                    Mat fw=p.back[a].inv();
                    for(auto& g:p.acts)stabilizer.insert(fw*g.step(a,n-1)*p.back[g.next(a)]);
                }
                assert(stabilizer.order()==target);
            }
            int nh=0;
            for(V h=1;h<(1u<<n);h++){
                Mat m,tmp;int l=top(h);
                swap(m.a[l],m.a[n-1]);
                for(int j=0;j<l;j++)if(h>>j&1)m.a[j]^=1<<l;
                U c=B.apply(m);
                int f=locate(c,tmp,false);
                if(f<0)continue;
                auto& a=flags[f];
                if(f==i)nh++;
                if(n<9){
                    Mat g=m*tmp;
                    assert(B.apply(g)==parents[a.parent].form(a.seed));
                    if(f==i)stabilizer.insert(g);
                    a.back=g.inv();
                }
                assert(a.label<0||a.label==ix);
                a.label=ix;
            }
            assert(nh>0);
            U numerator=(U((1<<n)-1)*base.mass*anchor.size)<<(n-1-p.qu.rad.size());
            assert(numerator%nh==0);
            U mass=numerator/nh;
            if(n<9){
                assert(mass*stabilizer.order()==gl(n));
                for(auto& g:stabilizer.small)assert(B.apply(g)==b);
            }
            reps.push_back({b,mass,stabilizer.small});
            total+=mass;
        }
        cerr<<n<<" flags "<<flags.size()<<" classes "<<reps.size()<<" mass "<<dec(total)<<endl;
        assert(total==(U(1)<<c3(n)));
    }
};
int main(){
    for(int v=0;v<512;v++){
        if(pc(v)==2)idx[v]=np++;
        if(pc(v)==3)triples[nt]=v,idx[v]=nt++;
    }
    Level layers[10];
    for(int n=2;n<=9;n++){
        layers[n].build(n==2?nullptr:&layers[n-1]);
        for(auto& r:layers[n].reps){
            cout<<n<<" "<<dec(r.mass);
            for(int j=0;j<c3(n);j++)if(r.bits>>j&1)cout<<" "<<triples[j];
            cout<<'\n';
        }
        cout.flush();
    }
}
