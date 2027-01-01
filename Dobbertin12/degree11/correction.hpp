#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; using V=uint32_t;
int low(U x){return __builtin_ctzll(x);}
int pc(U x){return __builtin_popcountll(x);}
constexpr U one=1;
vector<int> terms[4];
int idx[512];
struct Mat{
    V a[9]={1,2,4,8,16,32,64,128,256};
    V operator()(V x)const{V r=0;for(;x;x&=x-1)r^=a[low(x)];return r;}
};
struct Mod{
    U basis[36]={},mask=0;
    vector<int> A;
    int cubic(int x)const{int u=0;for(int v:A)u^=((x&v)==v);return u;}
    void init(const vector<int>& a){
        A=a;
        for(int j=0;j<9;j++){
            U y=0;
            for(int t:A)if((t>>j)&1)y^=one<<idx[t^(1<<j)];
            while(y){
                int k=63-__builtin_clzll(y);
                if(!basis[k]){basis[k]=y;break;}
                y^=basis[k];
            }
        }
        for(int i=0;i<36;i++)if(!basis[i])mask|=one<<i;
    }
    V q(U x)const{
        for(int j=35;j>=0;j--)if((x>>j)&1)x^=basis[j];
        assert(!(x&~mask)); V u=0;
        for(U y=mask;y;y&=y-1)u|=V((x>>low(y))&1)<<pc(mask&((y&-y)-1));
        return u;
    }
    U expand(V x)const{
        U v=0;
        for(U y=mask;y;y&=y-1,x>>=1)if(x&1)v|=y&-y;
        return v;
    }
};
struct Act{
    V f[4][256]={},d=0;
    Act(const Mod& M, const Mat& m){
        V p[512];bool used[512]={};
        U b=0,qm[36]={};
        for(int i=0;i<512;i++){
            V v=m(i);
            assert(v<512);
            assert(!used[v]);used[v]=1;
            p[i]=M.cubic(v)^M.cubic(i);
        }
        for(int i=1;i<512;i*=2)for(int j=0;j<512;j++)if(i&j)p[j]^=p[j^i];
        for(int t=0;t<512;t++)if(pc(t)>=3)assert(!p[t]);
        for(int t:terms[2]){
            if(p[t])b|=one<<idx[t];
            for(V i=m(t&-t);i;i&=i-1)for(V j=m(t^(t&-t));j;j&=j-1)
                if(low(i)!=low(j))qm[idx[(i&-i)|(j&-j)]]^=one<<idx[t];
        }
        d=M.q(b);
        for(int i=0;i<pc(M.mask);i++){
            V v=M.q(qm[low(M.expand(1u<<i))]);
            int k=1<<(i%8);
            for(int j=0;j<k;j++)f[i/8][j+k]=v^f[i/8][j];
        }
    }
    V linear(V v)const{return f[0][v&255]^f[1][(v>>8)&255]^f[2][(v>>16)&255]^f[3][v>>24];}
    V operator()(V v)const{return linear(v)^d;}
};
map<int,vector<int>> A;
void load(){
    for(int t=1;t<512;t++)if(pc(t)<=3){
        idx[t]=terms[pc(t)].size();terms[pc(t)].push_back(t);
    }
    ifstream ff("orbits.txt");
    string line;int id=0;
    while(getline(ff,line)){
        istringstream in(line);int n,t;string s;in>>n>>s;if(n!=9)continue;
        while(in>>t)A[id].push_back(t);
        id++;
    }
    assert(id==349);
}
