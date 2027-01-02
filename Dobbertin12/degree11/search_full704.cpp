// Heuristic feasibility search only. Input: model tag followed by ANF masks.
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
constexpr int M=2048, N=4096;
using Word=array<int,N>;
uint64_t seed=704;
uint64_t draw(){
    uint64_t z=(seed+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
void transform(Word &v) {
    for(int d=1;d<N;d*=2)
        for(int i=0;i<N;i+=2*d)
            for(int j=i;j<i+d;j++){
                int a=v[j], b=v[j+d];
                v[j]=a+b;
                v[j+d]=a-b;
            }
}
int nearest(int x,int low,int high) {
    int y=clamp(x,low,high)-low;
    return low+32*((y+15)/32);
}
void run(string tag, const vector<int>& masks,int starts,int steps){
    array<int,M> T{},phase;
    for(int a=0;a<M;a++)
        for(int b:masks) T[a]^=((a&b)==b);
    assert(accumulate(T.begin(),T.end(),0)==704);
    int bestPeak=N,bestLoss=1<<30;
    for(int restart=0;restart<starts;restart++){
        int origin=draw()%M;
        while(T[origin])origin=draw()%M;
        vector<int> lower;
        for(int b=0;b<M;b++)
            if(__builtin_popcount(b)<=2 && (draw()&1))lower.push_back(b);
        for(int a=0;a<M;a++) {
            phase[a]=T[a^origin];
            for(int b:lower)phase[a]^=((a&b)==b);
        }
        Word x, target, v, order;
        for(int& a:x)a=int(draw()%257)-128;
        for(int it=0;it<steps;it++){
            for(int a=0;a<M;a++){
                int h=T[a^origin]?48:64;
                target[a]=nearest(x[a],-h,h);
                int p=phase[a]?-8:8;
                target[M+a]=nearest(x[M+a],p-64,p+64);
            }
            target[0]=0;
            for(int a=0;a<N;a++)v[a]=2*target[a]-x[a];
            transform(v);
            iota(order.begin(),order.end(),0);
            nth_element(order.begin(),order.begin()+M,order.end(),[&](int a,int b){
                return v[a]!=v[b]?v[a]<v[b]:a<b;
            });
            for(int i=0;i<N;i++)v[order[i]]=i<M?-1:1;
            transform(v);
            assert(!v[0]);
            int peak=0,loss=0;
            for(int i=0;i<N;i++){
                peak=max(peak,abs(v[i]));
                int delta=v[i]-target[i];
                loss+=delta*delta;
                x[i]+=delta;
            }
            bestPeak=min(peak,bestPeak);
            bestLoss=min(loss,bestLoss);
            if(peak<=72){
                transform(v);
                cout<<"HIT "<<tag<<' '<<peak<<' ';
                for(int u:v)cout<<(u<0);
                cout<<endl;
                exit(1);
            }
        }
    }
    cout<<tag<<' '<<starts*steps<<' '<<bestPeak<<' '<<bestLoss<<endl;
}
int main(){
    string line;
    while(getline(cin,line)){
        istringstream row(line);
        string tag; row>>tag;
        vector<int> masks;
        for(int m;row>>m;)masks.push_back(m);
        run(tag,masks,16,512);
    }
}
