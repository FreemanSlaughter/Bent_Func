// Candidate four-dimensional frequency spaces with an absolute Walsh sum floor.
#include <algorithm>
#include <iostream>
#include <cassert>
#include <cstdlib>
using namespace std;
int h[512], limit, idx, rows[4], piv[4], span4[16], freecols[4];
long long count4;

template<int k> void extend(int total){
    constexpr int n=1<<k;
    int t=freecols[k];
    for(int q=t;;q=(q-1)&t){
        int b=rows[k]=piv[k]|q;
        int s=total;
        for(int i=0;i<n;i++){
            int v=span4[i]^b;
            if constexpr(k<3)span4[i+n]=v;
            s+=h[v];
        }
        if constexpr(k<3)extend<k+1>(s);
        else {
           count4++;
           if(s>=limit)cout<<idx<<' '<<rows[0]<<' '<<rows[1]<<' '<<rows[2]<<' '<<rows[3]<<' '<<s<<'\n';
        }
        if(!q)break;
    }
}
int main(){
    ios::sync_with_stdio(false);
    while(cin>>idx>>limit){
        for(int &t:h){cin>>t;t=abs(t);}
        assert(cin);
        count4=0;
        for(int p=1;p<512;p++)if(__builtin_popcount(p)==4){
            int j=0;
            for(int a=p;a;a&=a-1){
                int b=a&-a;
                piv[j]=b;
                freecols[j++]=(b-1)&~p;
            }
            extend<0>(h[0]);
        }
        assert(count4==3309747);
    }
}
