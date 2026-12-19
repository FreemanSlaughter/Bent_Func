// Enumerate one affine section using the cubic moment identity.
// Input supplied by cut_models.py. Compile with C++20, assertions enabled.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif

int q(int x) { return popcount(unsigned(x & (x>>1) & 341)) % 2; }
int pair_bit(int x,int y) { return q(x)^q(y)^q(x^y); }
int id, E[16], d, a, wt[1024], bits[1024], k, tmax, negatives[16], ones;
bool in_H(int x) { return wt[x]%4 == 3; }
bool in_E(int x) { return find(E,E+16,x) != E+16; }
vector<int> low_sites, high_sites, chosen;
long long low_count, gram_count, spectrum_count, remaining, special;

struct Gram {
    int row[11]={};
    void flip(int x) {
        x |= 1024;
        for (int y=x; y; y &= y-1) row[countr_zero(unsigned(y))] ^= x;
    }
};
Gram initial;
struct Basis {
    int pivots[11]={};
    int rank=0;
    bool contains(int x) const {
        while (x) {
            int i=countr_zero(unsigned(x));
            if (!pivots[i]) return false;
            x ^= pivots[i];
        }
        return true;
    }
    explicit Basis(const Gram& g) {
        for (int x:g.row) while (x) {
            int i=countr_zero(unsigned(x));
            if (!pivots[i]) { rank++; pivots[i]=x; break; }
            x ^= pivots[i];
        }
    }
};

void add(int x) {
    chosen.push_back(x);
    for (int y=bits[x]; y; y &= y-1) negatives[countr_zero(unsigned(y))]++;
}
void pop_site() {
    int x=chosen.back();
    chosen.pop_back();
    for (int y=bits[x]; y; y &= y-1) negatives[countr_zero(unsigned(y))]--;
}
int lower[16],upper[16];
bool counts_possible() {
    for (int i=0;i<16;i++) {
        int e=E[i], parity=0;
        for (int v:E) if (in_H(v^d)) parity ^= q(e^v^d);
        lower[i]=99; upper[i]=-99;
        bool match=q(e^low_sites[0]) == q(e^a^low_sites[0]);
        for (int z:{14,6,-2,-10,-18}) if ((z==14)==in_E(e^a)) {
            int h=(14+(match?z:-z))/2;
            if ((k-h)%2) continue;
            int num=(k-h)/2;
            if (num<0 || num>k || num>9 || 9-num>32-k || num%2!=parity) continue;
            lower[i]=min(lower[i],num);
            upper[i]=max(upper[i],num);
        }
        if (lower[i]>upper[i]) return false;
    }
    return true;
}

int half(int u,int h) { return popcount(unsigned(u&h))%2; }
bool residual_ranks(int limit,bool complete) {
    int n=32-int(chosen.size());
    if (n>=20) return true;
    vector<int> pool;
    if (complete) {
        int cap=144-5*(n-1)+4*ones;
        for (int u:chosen) cap-=wt[u];
        for (int u=0;u<1024;u++) if (!in_H(u) && wt[u]<=cap) pool.push_back(u);
        if (int(pool.size())<n) return false;
    }
    for (int h=1;h<=limit;h++) {
        Gram g[2];
        for (int e:E) g[half(e^d,h)].flip(e^d);
        for (int u:chosen) g[half(u,h)].flip(u);
        Basis B[2]={Basis(g[0]),Basis(g[1])};
        int r=B[0].rank+B[1].rank;
        if (r>n) return false;
        if (complete && r==n) {
            erase_if(pool,[&](int u){return !B[half(u,h)].contains(u|1024);});
            if (int(pool.size())<n) return false;
        }
    }
    return true;
}

// Verify the numerical premises for the final argument in model 5.
void five() {
    assert(id==5 && a==640 && !in_H(0) && k==8 && ones==3);
    assert(in_E(0) && in_E(128));
    assert(count_if(chosen.begin(),chosen.end(),[](int u){return u&64;})==4);
    assert(count_if(chosen.begin(),chosen.end(),[](int u){return q(u);})==4);
    assert(count_if(chosen.begin(),chosen.end(),[](int u){return q(u^128);})==4);
    for (int u:chosen) assert(wt[u]==3);
    Gram g;
    for (int e:E) if ((e^d)&64) g.flip(e^d);
    for (int u:chosen) if (u&64) g.flip(u);
    for (int i=0;i<11;i++) assert(g.row[i]==(i==7?512:i==9?128:0));
    for (int u=320;u<384;u++) {
        int light=0;
        for (int j:{0,128,512,640}) light += wt[u^j]<=5;
        assert(light==1);
    }
    int light_negative=0;
    for (int u=0;u<1024;u++) if (!(u&320) && q(u) && wt[u]<=5) light_negative++;
    assert(light_negative==1);
}

void full() {
    gram_count++;
    int need=8;
    for (int i=0;i<16;i++) {
        int z=2*(k-2*negatives[i])-14;
        int e=E[i],u=chosen[0];
        if (q(e^u)!=q(e^a^u)) z=-z;
        if (in_E(e^a) ? z!=14 : (z>6 || z<-18 || (z+18)%8)) return;
        if (z==-18) need--;
    }
    for (int x=0;x<1024;x++) if (x<(x^a)) {
        if (in_E(x) || in_E(x^a)) continue;
        int s=0;
        for (int u:chosen) s+=1-2*q(x^u);
        if (q(x^chosen[0])==q(x^a^chosen[0])) {
            if (s>6 || s<-18) return;
            need-=max(0,(-s-10)/4);
        } else {
            if (abs(s)>12) return;
            if (abs(s)==12) need--;
        }
        if (need<0) return;
    }
    spectrum_count++;
    if (!residual_ranks(1023,true)) return;
    if (id==5) { five(); special++; return; }
    remaining++;
}

void high(Gram g,int lo,int t,int budget,const int *pool,int n) {
    Basis B(g);
    if (B.rank>t) return;
    for (int j=0;j<16;j++)
        if (negatives[j]>upper[j] || negatives[j]+t<lower[j]) return;
    if (t>=4 && !residual_ranks(32,false)) return;
    if (!t) { full(); return; }
    int small[512];
    if (B.rank>=t-1) {
        int m=0;
        if (n-lo>(1<<B.rank)) {
            // For a small span, enumerate it directly in place of scanning the pool.
            int v[512]={}; int z=1;
            for (int b:B.pivots) if (b) {
                for (int j=0;j<z;j++) v[j+z]=v[j]^b;
                z*=2;
            }
            int xmin=lo?pool[lo-1]+1:0;
            for (int j=0;j<z;j++) {
                int x=v[j]^1024;
                if (x>=xmin && x<1024 && in_H(x) && wt[x]>3 && wt[x]<=7+4*budget)
                    small[m++]=x;
            }
            sort(small,small+m);
        } else {
            for (int j=lo;j<n;j++)
                if (B.contains(pool[j]|1024) && wt[pool[j]]<=7+4*budget)
                    small[m++]=pool[j];
        }
        n=m; lo=0; pool=small;
    }
    for (int j=lo;j<=n-t;j++) {
        int x=pool[j],cost=(wt[x]-7)/4;
        if (cost>budget) continue;
        g.flip(x); add(x);
        high(g,j+1,t-1,budget-cost,pool,n);
        pop_site(); g.flip(x);
    }
}

struct Permutation {
    int p[4][256];
    explicit Permutation(const vector<int>& x) {
        for (int j=0;j<4;j++) {
            p[j][0]=0;
            for (int i=1;i<256;i++) {
                int bit=8*j+countr_zero(unsigned(i));
                p[j][i]=p[j][i&(i-1)]^(bit<(int)x.size()?1<<x[bit]:0);
            }
        }
    }
    int operator()(int m) const {
        return p[0][m&255]^p[1][(m>>8)&255]^p[2][(m>>16)&255]^p[3][m>>24];
    }
};
vector<Permutation> group;
void read_actions() {
    int ng,nb;
    cin>>ng>>nb;
    assert(ng>0 && nb==(int)low_sites.size() && nb<31);
    vector<vector<int>> gens(ng,vector<int>(nb));
    for (auto& g:gens) for (int& i:g) { cin>>i; assert(i>=0 && i<nb); }
    assert(cin);
    set<vector<int>> seen;
    vector<vector<int>> queue=gens;
    group.clear();
    for (size_t i=0;i<queue.size() && i<5000;i++) {
        auto p=queue[i];
        if (!seen.insert(p).second) continue;
        group.emplace_back(p);
        for (auto g:gens) {
            for (int& v:g) v=p[v];
            if (!seen.count(g)) queue.push_back(g);
        }
    }
}
bool canonical(int m) {
    for (const auto& g:group) if (g(m)<m) return false;
    return true;
}

void low(Gram g,int lo,int left,int mask=0) {
    if (left<=tmax && canonical(mask)) {
        low_count++;
        high(g,0,left,tmax-left,high_sites.data(),high_sites.size());
    }
    if (!left) return;
    for (int j=lo;j<=int(low_sites.size())-max(1,left-tmax);j++) {
        int x=low_sites[j];
        g.flip(x); add(x);
        low(g,j+1,left-1,mask|(1<<j));
        pop_site(); g.flip(x);
    }
}

int main() {
    int cases=0;
    cin>>cases;
    assert(cases>0);
    for (int model=0;model<cases;model++) {
        cin>>id;
        d=ones=0; low_sites.clear(); high_sites.clear(); initial={};
        for (int& e:E) { cin>>e; assert(cin && e>=0 && e<1024); if (q(e)) d^=e; }
        for (int x=0;x<1024;x++) {
            wt[x]=bits[x]=0;
            for (int i=0;i<16;i++) if (q(E[i]^x)) { bits[x]|=1<<i; wt[x]++; }
            assert(wt[x]%2==1);
            if (wt[x]==1) ones++;
            if (in_H(x)) (wt[x]==3?low_sites:high_sites).push_back(x);
        }
        read_actions();
        for (int e:E) if (in_H(e^d)) initial.flip(e^d);
        for (a=1;a<1024;a++) {
            bool ok=true;
            for (int x=0;x<1024;x++) if (pair_bit(x,a)!=(in_H(x)^in_H(0))) {
                ok=false; break;
            }
            if (ok) break;
        }
        assert(a<1024 && low_sites.size()+high_sites.size()==512);
        for (k=8;k<=24;k++) if (counts_possible()) {
            tmax=(k-8)/2+ones;
            low_count=gram_count=spectrum_count=remaining=special=0;
            low(initial,0,k);
            cout<<id<<" k="<<k<<" low="<<low_count<<" gram="<<gram_count
                <<" spectrum="<<spectrum_count<<" special="<<special
                <<" remaining="<<remaining<<endl;
            assert(remaining==0);
        }
    }
}
