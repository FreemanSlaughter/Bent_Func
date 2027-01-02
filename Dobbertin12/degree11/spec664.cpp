// Compute the absolute Walsh histogram of each phase satisfying the first budget.
// Input decimal masks use the order in phase576.md.
#include <bits/stdc++.h>
using namespace std;
using U = unsigned long long;
int main(){
    int f[2048], top[2048], mult[55][2048];
    for(int x=0; x<2048; ++x){
        int z=x>>6;
        top[x]=(!(x&7))^(!(x&56))^((x>>10)&((z&(z>>1))^((z>>2)&(z>>3))));
        int n=0;
        for(int i=0;i<11;i++) for(int j=0;j<i;j++) mult[n++][x]=(x>>i)&(x>>j)&1;
    }
    static int lookup[7][256][2048];
    for(int j=0;j<7;j++)for(int a=1;a<(j==6?128:256);a++){
        int bit=j*8+__builtin_ctz(a);
        for(int x=0;x<2048;x++)
            lookup[j][a][x]=lookup[j][a&(a-1)][x]^mult[bit][x];
    }
    int cnt=0, kept=0;
    U g;
    while(cin>>g){
        ++cnt;
        assert(g<(1ull<<55));
        copy(top,top+2048,f);
        for(int j=0;j<7;j++){
            auto &tab=lookup[j][(g>>(8*j))&255];
            for(int x=0;x<2048;x++) f[x]^=tab[x];
        }
        for(int &x:f)x=1-2*x;
        for(int i=1;i<2048;i*=2)for(int k=0;k<2048;k+=2*i)for(int x=k;x<k+i;x++){
            int a=f[x],b=f[x+i];
            f[x]=a+b;f[x+i]=a-b;
        }
        int hist[129]={},left=1172,sum=0;
        for(int v:f){assert(v%16==0);hist[abs(v)/16]++;}
        for(int i=128;i>0;i--){
            int k=min(hist[i],left);
            left-=k;sum+=k*i;
        }
        if(sum<8*(32+296+60))continue;
        cout<<g<<":";
        for(int i=128;i>0;i--)if(hist[i])cout<<" "<<i<<"."<<hist[i];
        cout<<"\n";kept++;
    }
    cerr<<"phase masks "<<cnt<<" after first budget "<<kept<<"\n";
}
