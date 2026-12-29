// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Find all 8-spaces on which twenty alternating six-forms vanish together.
// Each coefficient is a 20-bit vector. The index is a subset of 14 coordinates.
#include <cstdio>
#include <cstdint>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <omp.h>
using namespace std;
using U=unsigned;
using L=unsigned long long;
constexpr int N=1<<14;
U coeff[N];
struct Search {
    U pivot[5], comp[9], freebits[5][7], dim[5], row[5];
    vector<U> need[5];
    U layer[6][N];
    L tested=0, hits=0, completed=0;
    // Multilinear evaluation. Repeated basis vectors contribute zero.
    static U evaluate(const U* v, int n, U mask=0) {
        if(n==0) return coeff[mask];
        U r=0;
        for(U m=v[0]&~mask; m; m&=m-1) r^=evaluate(v+1,n-1,mask|(m&-m));
        return r;
    }
    bool compatible(U a,U b) {
        U v[6]={a,b,0,0,0,0};
        for(int i=0;i<5;++i) {
            int k=2;
            for(int j=0;j<5;++j) if(j!=i) v[k++]=row[j];
            if(evaluate(v,6))return false;
        }
        return true;
    }
    bool compatible(U a,U b,U c){
        U v[6]={a,b,c,0,0,0};
        for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)for(int k=j+1;k<5;++k){
            v[3]=row[i];v[4]=row[j];v[5]=row[k];
            if(evaluate(v,6))return false;
        }
        return true;
    }
    // Complete the five-space by a reduced triple in its nine-coordinate complement.
    void extend(const U *r,int d){
        vector<U> choices;
        for(U s=1;s<512;s++){
            U v=0,w=0;
            for(U x=s;x;x&=x-1){
                int k=__builtin_ctz(x);
                v^=comp[k]; w^=r[k];
            }
            if(!w)choices.push_back(v);
        }
        if(choices.size()+1!=(1u<<(9-d)))throw logic_error("rank");
        for(U a:choices)for(U b:choices){
            if((a&-a)>=(b&-b) || (a&(b&-b)) || !compatible(a,b))continue;
            for(U c:choices){
                if((b&-b)>=(c&-c) || ((a|b)&(c&-c)))continue;
                if(!compatible(a,c)||!compatible(b,c)||!compatible(a,b,c))continue;
                if(completed<5){
                    #pragma omp critical
                    printf("W %u %u %u %u %u %u %u %u\n",row[0],row[1],row[2],row[3],row[4],a,b,c);
                }
                ++completed;
            }
        }
    }
    inline int rank(const U *v) {
        U b[20]={};
        int r=0;
        for(int j=0; j<9;++j) {
            U t=v[j];
            while(t) {
                int k=__builtin_ctz(t);
                if(!b[k]) {
                    b[k]=t;
                    if(++r==7)return r;
                    break;
                }
                t ^= b[k];
            }
        }
        return r;
    }
    // Vary the first row in Gray order and update all nine contractions at once.
    void last() {
        U t[7][9]={};
        for(unsigned a=0;a<=dim[0];++a) {
            U v=freebits[0][a];
            for(int i=0;i<9;++i) if(v!=comp[i])t[a][i]=layer[1][v|comp[i]];
        }
        U r[9]={};
        U u=0;
        tested+=1<<dim[0];
        for(U j=0;j<(1u<<dim[0]);++j){
            int k=j?1+__builtin_ctz(j):0;
            u ^= freebits[0][k];
            for(int i=0;i<9;++i)r[i]^=t[k][i];
            int d=rank(r);
            if(d<=6){
                row[0]=u;
                extend(r,d);
                ++hits;
            }
        }
    }
    // layer[i] is obtained by contracting rows 4 through i in descending order.
    void recurse(int i) {
        if(i==0){last();return;}
        row[i]=0;
        for(U j=0;j<(1u<<dim[i]);++j){
            int k=j?1+__builtin_ctz(j):0;
            U x=freebits[i][k];
            row[i]^=x;
            if(j==0)for(U m:need[i])layer[i][m]=layer[i+1][m|x];
            else for(U m:need[i])if(!(m&x))layer[i][m]^=layer[i+1][m|x];
            recurse(i-1);
        }
    }
    // Pivots lie among the first 11 coordinates, with low bits first.
    void run(U pivots) {
        int p=0,c=0;
        for(U i=1;i<N;i*=2)if(pivots&i)pivot[p++]=i;else comp[c++]=i;
        U removed=0;
        for(int i=4;i>=0;--i){
            dim[i]=0;
            freebits[i][0]=pivot[i];
            for(int j=0;j<6;++j)if(comp[j]>pivot[i])freebits[i][++dim[i]]=comp[j];
            removed|=pivot[i];
            need[i].clear();
            for(U s=1;s<N;++s)if(!(s&removed)&&__builtin_popcount(s)==i+1)
                need[i].push_back(s);
        }
        recurse(4);
    }
};
int main(){
    int n=0;
    U m,c;
    bool seen[N]={};
    while(scanf("%u%u",&m,&c)==2) {
        if(m>=N || __builtin_popcount(m)!=6 || c>=(1u<<20) || seen[m])return 1;
        seen[m]=true;
        coeff[m]=c;
        ++n;
    }
    if(n!=3003)return 1;
    vector<U> v;
    for(U s=0;s<2048;++s)if(__builtin_popcount(s)==5)v.push_back(s);
    L tested=0,hits=0,completed=0;
    #pragma omp parallel reduction(+:tested,hits,completed)
    {
        Search z;
        copy(coeff,coeff+N,z.layer[5]);
        #pragma omp for schedule(dynamic)
        for(int i=0;i<(int)v.size();++i) {
            z.run(v[i]);
        }
        tested+=z.tested;hits+=z.hits;completed+=z.completed;
    }
    printf("Five-spaces: %llu, passing rank test: %llu, completed: %llu\n",tested,hits,completed);
    return tested!=3548836819ULL || hits!=11468 || completed!=0;
}
