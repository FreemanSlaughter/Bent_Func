// Weight 548, u=640. See u640.md.
#include <bits/stdc++.h>
using namespace std;
#include "channel532.hpp"

int L[64],deltaE[64],Q[16],G[64][16],tr[64],basis[16];
int quadratic(int v,int mask,int dim){
    int k=0,z=0;
    for(int i=0;i<dim;i++)for(int j=0;j<i;j++,k++)
        z^=(v>>i)&(v>>j)&(mask>>k);
    return z&1;
}
void fw64(int *v){
    for(int h=1;h<64;h*=2)for(int i=0;i<64;i+=2*h)for(int j=0;j<h;j++){
        int x=v[i+j],y=v[i+j+h];
        v[i+j]=x+y;v[i+j+h]=x-y;
    }
}

int level[16],budget,limit,T[2][64],r[6],f[6],s[16],p,g;
int price[2][128],mmin[2],order[2][128],suf[7];
long long visited,tested,remaining;
int best,dualMin;

void test(int k,int z){
    visited++;
    // Extend each affine slope coordinate to all 16 positions.
    for(int j=0;j<6;j++)s[r[j]]=f[j]%64;
    for(int i=0;i<16;i++)if(Q[i]){
        s[i]=0;
        for(int j=0;j<5;j++)if(basis[i]>>j&1)s[i]^=f[j]%64;
    }
    for(int b=0;b<64;b++)if(tr[b]==z){
        tested++;
        // Partial e transforms. The constants of the affine words on Q=0
        // are already accounted for by tr[b], up to a y character.
        alignas(64) short X[16][64];
        for(int i=0;i<16;i++)for(int j=0;j<64;j++)
            X[i][j]=Q[i]?T[level[i]][j^s[i]]*(1-2*G[b][i]):0;
        for(int t=1;t<16;t*=2)for(int i=0;i<16;i+=2*t)for(int j=i;j<i+t;j++)
            for(int l=0;l<64;l++){
                int x=X[j][l],y=X[j+t][l];
                X[j][l]=x+y;X[j+t][l]=x-y;
            }
        int pen=0;
        for(int i=0;i<16;i++)for(int j=0;j<64;j++)
            pen+=max(0,abs(X[i][j])-16);
        pen=64*p-4*pen;
        assert(pen>=1536);
        int base=32*(60+7*k);
        best=min(best,pen+base);
        if(pen+base>32*budget)continue;
        remaining++;
        Vec U{},gap{};
        for(int e=0;e<64;e++)for(int y=0;y<16;y++){
            U[e*16+y]=(L[e]==level[y])*Q[y]*
              (1-2*(deltaE[e]^quadratic(e,g,6)^dot(e,s[y])^G[b][y]));
            gap[e*16+y]=36;
        }
        Vec temp=U;
        assert(pen==64*p-4*fw(temp.data()));
        assert(k==6);
        int bound=dual(U,gap,16,999999);
        assert(bound+base>32*budget);
        dualMin=min(dualMin,bound);
    }
}
void dfs(int i,int k,int z){
    int a=level[r[i]];
    for(int j=0;j<128;j++){
        int u=order[a][j], c=price[a][u];
        if(k+c+suf[i+1]>limit)break;
        f[i]=u;
        if(i<5)dfs(i+1,k+c,z^u);
        else if(((z^u)&63)==0)test(k+c,((z^u)>>6)^1);
    }
}
void go(int v,int offset){
    visited=tested=remaining=0;best=dualMin=INT_MAX;
    int n=0,m=0,ng=0;p=0;
    for(int i=0;i<16;i++){
        level[i]=dot(i,v)^offset;
        if(!Q[i])r[ng++]=i;
        for(int e=0;e<64;e++){
            int M=L[e]^level[i];
            n+=M^Q[i];m+=M;p+=Q[i]*(!M);
        }
    }
    assert(ng==6);
    assert((n==496||n==528)&&2*p==n+640-m);
    budget=(152*n+63232-112*548-16*m-96*640)/32;
    limit=(budget-60-48)/7;
    for(int i=0;i<16;i++)if(Q[i]){
        int hits=0;
        for(int a=1;a<32;a++){
            int j=0;
            for(int k=0;k<5;k++)if(a>>k&1)j^=16+r[k];
            if(j==16+i){basis[i]=a;hits++;}
        }
        assert(hits==1);
    }
    int count=0;
    for(g=0;g<32768;g++){
        for(int a=0;a<2;a++){
            for(int i=0;i<64;i++)T[a][i]=(L[i]==a)*(1-2*(deltaE[i]^quadratic(i,g,6)));
            fw64(T[a]);
            for(int i=0;i<128;i++){
                price[a][i]=(36-8*a-(1-2*(i>>6))*T[a][i%64])/2;
                assert(price[a][i]%2==1);
                order[a][i]=i;
            }
            mmin[a]=*min_element(price[a],price[a]+128);
        }
        for(int i=5;i>=0;i--)suf[i]=suf[i+1]+mmin[level[r[i]]];
        if(suf[0]>limit)continue;
        count++;
        for(int a=0;a<2;a++)sort(order[a],order[a]+128,
          [&](int i,int j){return price[a][i]<price[a][j];});
        dfs(0,0,0);
    }
    cout<<"v="<<v<<" offset="<<offset<<" n="<<n<<" m="<<m<<" cap="<<32*budget
        <<" kmax="<<limit<<" polars="<<count<<" signs="<<visited
        <<" spectra="<<tested;
    if(tested)cout<<" minimum="<<best;
    cout<<" before masks="<<remaining;
    if(remaining)cout<<" least weighted penalty="<<dualMin;
    cout<<endl;
}
int main(){
    for(int i=0;i<64;i++){
        int a=__builtin_popcount(i);
        L[i]=1^(a/2%2);deltaE[i]=a==0||a>=5;
        if(i<16)Q[i]=(a+1)/2%2;
    }
    for(int b=0;b<64;b++)for(int i=0;i<16;i++){
        G[b][i]=quadratic(i,b,4);
        if(!Q[i])tr[b]^=G[b][i];
    }
    assert(count(tr,tr+64,1)==32);
    for(int a:{0,1,3})for(int b:{1,0})go(a,b);
}
