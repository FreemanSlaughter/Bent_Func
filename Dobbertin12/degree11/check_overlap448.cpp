// Weight 448, index plane meeting the six-dimensional triple span.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

using namespace std;
using I=long long;
inline int bit(int x,int j) { return (x>>j)&1; }
inline int dot(int a,int b) { return __builtin_parity(a&b); }
using Spectrum=array<int,2048>;
void transform(Spectrum& a) {
    for(int k=1;k<2048;k*=2)
        for(int i=0;i<2048;i++) if(!(i&k)) {
            int x=a[i], y=a[i+k];
            a[i]=x+y; a[i+k]=x-y;
        }
}
struct Plane {
    int r;
    array<int,2048> residue;
    array<int,64> partner;
};
// Restrict the polar form and diagonalize into pairs and radical.
vector<Plane> planes(const Spectrum& s) {
    vector<Plane> out;
    for(int a=1;a<8;a++) for(int b=1;b<8;b++) {
        vector<int> e={64,128,256,512,1024};
        int i=0,j=0;
        for(int v=1;v<8;v++) {
            if(!dot(a,v) && i++<2)e.push_back(v);
            if(!dot(b,v) && j++<2)e.push_back(v<<3);
        }
        assert(e.size()==9);
        for(int p:{0,1}) for(int q:{0,1}) {
            auto f=e;
            int t=(p?(-a&a):0) ^ ((q?(-b&b):0)<<3);
            auto B=[&](int x,int y){return s[t]*s[t^x]*s[t^y]*s[t^x^y]<0;};
            vector<int> rad;
            Plane z{};
            while(!f.empty()){
                int x=f.back();f.pop_back();
                auto it=find_if(f.begin(),f.end(),[&](int y){return B(x,y);});
                if(it==f.end()){rad.push_back(x);continue;}
                int y=*it;f.erase(it);z.r++;
                for(int& v:f){int r=B(x,v),l=B(y,v);v^=(r?y:0)^(l?x:0);}
                for(int i=0;i<64;i++) z.partner[i]^=(dot(i,x)?y:0)^(dot(i,y)?x:0);
            }
            for(int t0=0;t0<2048;t0++)
                for(int v:rad)z.residue[t0]=2*z.residue[t0]+dot(v,t0);
            out.push_back(z);
        }
    }
    return out;
}
int W[]={0,0,32,64,92};
int ntests[3]={};
int lefts[3]={};
int lowleft[3]={};
int test(int g,int i,int j,int d,int k) {
    Spectrum s{};
    for(int t=0;t<2048;t++) {
        int a=t&7,b=(t>>3)&7,u=t>>6;
        int f=(a==0)^(b==0);
        for(int z=0;z<g;z++) f^=bit(u,4-2*z)&bit(u,3-2*z);
        for(int z=0;z<i;z++)f^=bit(a,z)&bit(u,z);
        for(int z=0;z<j;z++)f^=bit(b,z)&bit(u,i+z);
        for(int z=0;z<d;z++)f^=(bit(a,i+z)^bit(b,j+z))&bit(u,i+j+z);
        for(int z=0;z<k;z++)f^=bit(a,i+d+z)&bit(b,j+d+z);
        s[t]=1-2*f;
    }
    const auto flats=planes(s);
    assert(flats.size()==196);
    transform(s);
    int m=256;
    for(int& t:s) {
        m=min(m,256-abs(t)/2);
        assert(t%16==0);
        t/=16;
    }
    int count=0;
    m=max(64,m);
    // Each index plane overlapping the triple span, exactly once.
    for(int x=1;x<64;x++) for(int y=x+1;y<2048;y++){
        if((x^y)<y) continue;
        int r=y<64?2:1;
        count++; ntests[r]++;
        I total=0;
        for(const auto& p:flats){
            int u=p.residue[x],v=p.residue[y];
            int diff=(u&&v&&u!=v)?1:(!u&&!v&&dot(p.partner[x],y))?-1:0;
            assert(p.r+diff>=0&&p.r+diff<=4);
            total+=W[p.r]+W[p.r+diff];
        }
        auto lower=[&](I m){
            I start=m/2;
            I denom=98*max(784LL,1024-start);
            return (7*448+m+16+12*start)+(12*784*max(0LL,total-98*start)+denom-1)/denom;
        };
        if(lower(m)>6656)continue;
        lowleft[r]++;
        // Four affine placements of the index-zero cell.
        int hist[4][385]={}, peak[4]={};
        int ux=x&-x,uy=y&-y;
        if(ux==uy)uy=(x^y)&-(x^y);
        for(int t=0;t<2048;t++) if(!(t&(ux|uy))){
            int a=s[t],b=s[t^x],c=s[t^y],d=s[t^x^y];
            auto process=[&](int e,int a,int b,int c,int d){
                int h=a+b+c+d;
                peak[e]=max(peak[e],abs(h));
                hist[e][abs(4*a-h)]++;
                hist[e][abs(4*b-h)]++;
                hist[e][abs(4*c-h)]++;
                hist[e][abs(4*d-h)]++;
            };
            process(0,a,b,c,d);process(1,a,-b,c,-d);process(2,a,b,-c,-d);process(3,a,-b,-c,d);
        }
        for(int e=0;e<4;e++){
            int h=256-2*peak[e];
            if(h<64)continue;
            int upper=-512,rem=1020+(6656-16-7*h)/32;
            for(int z=384;z>0&&rem;z--){
                int used=min(rem,hist[e][z]);upper+=used*z;rem-=used;
            }
            if(2*lower(h)<=min(2*6656,upper)){
                lefts[r]++;
            }
        }
    }
    return count;
}
int main(){
    int rows=0,count=0;
    for(int g:{0,1,2})for(int i=0;i<=3;i++)for(int j=0;j<=i;j++)
        for(int d=0;d<=min(3-i,5-i-j-2*g);d++)for(int k=0;k<=3-i-d;k++) {
            count+=test(g,i,j,d,k); rows++;
        }
    assert(rows==71 && count==4483437);
    assert(ntests[1]==4437216 && ntests[2]==46221);
    assert(lefts[1]==0 && lefts[2]==0);
    cout<<"Weight 448 excluded for restrictions of ranks four and five. "
        <<rows<<" profiles, "<<count<<" profile and plane pairs.\n";
}
