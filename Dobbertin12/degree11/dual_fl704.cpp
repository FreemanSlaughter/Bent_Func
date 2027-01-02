// Integer dual comparison for the odd Walsh half. See dual_fl704.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
constexpr int N=2048;
using Int=int64_t;
using Word=array<Int,N>;
constexpr Int F=1024, scale=N*F;

void walsh(Word& x){
    for(int d=1;d<N;d*=2)
        for(int i=0;i<N;i+=2*d)
            for(int j=i;j<i+d;j++){
                Int a=x[j],b=x[j+d];
                x[j]=a+b;
                x[j+d]=a-b;
            }
}

// Each iterate gives its own integer certificate, irrespective of
// convergence. Return the largest possible D under the tested cuts.
int filter(const Word& r, int c, int dmin, int dmax, int ecap){
    Word spec=r,alpha{},z,mags,v;
    walsh(spec);
    for(Int& x:spec)x*=scale/32;
    const int m=1024+dmin/2;
    for(int i=0;i<64;i++){
        Int bill=0;
        for(int j=0;j<N;j++){
            z[j]=r[j]*alpha[j];
            bill+=alpha[j]*(alpha[j]>=0?36:-28);
        }
        walsh(z);
        for(int j=0;j<N;j++)mags[j]=abs(z[j]=spec[j]-z[j]);
        nth_element(mags.begin(),mags.begin()+N-m,mags.end());
        Int t=min(8*scale,mags[N-m]);
        Int e=bill+m*t-(128+4*dmin)*scale;
        int big=0,ties=0;
        for(Int x:mags){
            if(x>t){ e+=x-t; big++; }
            if(x==t)ties++;
        }
        if(!i)assert(e/scale==ecap);
        if(e<3*c*scale)return dmin-2;
        while(dmax>dmin&&e-(dmax-dmin)/2*(8*scale-t)<3*c*scale)dmax-=2;
        if(ties==0 || big>m)break;
        Int f=(F*(m-big)+ties/2)/ties;
        for(int j=0;j<N;j++){
            Int x=z[j],u=abs(x)>t?F:abs(x)==t?f:0;
            v[j]=x>0?u:x<0?-u:0;
        }
        walsh(v);
        bool same=true;
        int rate=1;
        while(rate*rate<i+1)rate++;
        for(int j=0;j<N;j++){
            Int a=alpha[j]*rate+r[j]*v[j];
            Int b=max(Int(0),a-36*F)+min(Int(0),a+28*F);
            Int value=b/rate;
            same &= value==alpha[j];
            alpha[j]=value;
        }
        if(same)break;
    }
    return dmax;
}
int main(int argc,char**argv){
    assert(argc==2);
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int dmin=atoi(argv[1]),dim,n;
    assert(dmin>=310&&dmin<=480&&dmin%2==0);
    cin>>dim>>n;assert(dim==11&&n>=1);
    Word core;
    core.fill(1);
    for(int i=0;i<n;i++){
        int m;cin>>m;assert(0<m&&m<N&&__builtin_popcount(m)==3);
        for(int x=0;x<N;x++)if((x&m)==m)core[x]*=-1;
    }
    vector<int> pairs;
    for(int x=0;x<N;x++)if(__builtin_popcount(x)==2)pairs.push_back(x);
    uint64_t g,rows=0,left=0,tighter=0;
    int c,e,dmax,h[4];
    while(cin>>g){
        cin>>c>>e>>dmax>>h[0]>>h[1]>>h[2]>>h[3];
        assert(cin&&g<(1ULL<<55)&&c>=0&&c<=2048&&dmax<=480&&dmax>=dmin&&!(dmax&1));
        rows++;
        Word r=core;
        for(uint64_t y=g;y;y&=y-1){
            int m=pairs[__builtin_ctzll(y)];
            for(int x=0;x<N;x++)if((x&m)==m)r[x]*=-1;
        }
        int d=filter(r,c,dmin,dmax,e);
        if(d<dmin)continue;
        left++;tighter+=d<dmax;
        cout<<g<<' '<<c<<' '<<e<<' '<<d;
        for(int a:h)cout<<' '<<a;
        cout<<'\n';
    }
    assert(cin.eof());
    cerr<<"dual "<<rows<<' '<<left<<' '<<tighter<<'\n';
}
