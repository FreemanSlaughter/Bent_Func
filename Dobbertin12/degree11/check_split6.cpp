// Rank two, divided square on six coordinates, split cubic, minimum odd weight.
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
using Spectrum=array<int,512>;
void transform(Spectrum& a) {
    for(int k=1;k<512;k*=2)
        for(int i=0;i<512;i++) if(!(i&k)) {
            int x=a[i], y=a[i+k];
            a[i]=x+y; a[i+k]=x-y;
        }
}
struct Plane {
    int r;
    array<int,512> residue;
};
vector<Plane> planes(const Spectrum& s) {
    vector<Plane> out;
    for(int a=1;a<8;a++) for(int b=1;b<8;b++) {
        array<int,7> e{0,0,0,0,64,128,256};
        int i=0,j=2;
        for(int v=1;v<8;v++) {
            if(!dot(a,v) && i<2)e[i++]=v;
            if(!dot(b,v) && j<4)e[j++]=v<<3;
        }
        for(int p:{0,1}) for(int q:{0,1}) {
            int t=(p?-a&a:0) ^ ((q?-b&b:0)<<3);
            vector<int> rad;
            for(int z=0;z<128;z++) {
                int u=0;
                for(int l=0;l<7;l++) if(bit(z,l))u^=e[l];
                bool ok=true;
                for(int v:e) if(s[t]*s[t^v]*s[t^u]*s[t^u^v]!=1)ok=false;
                if(ok)rad.push_back(u);
            }
            int n=rad.size();
            assert(n==2||n==8||n==32||n==128);
            Plane p0{};
            p0.r=(7-__builtin_ctz(n))/2;
            // The radical list is in binary coordinate order. Entries
            // with power-of-two indices give its echelon basis.
            for(int l=1;l<n;l*=2)
                for(int t0=0;t0<512;t0++)
                    p0.residue[t0]=2*p0.residue[t0]+dot(rad[l],t0);
            out.push_back(p0);
        }
    }
    return out;
}
int gramrank[32768];
// Encoding of alternating matrices via the three coefficients in a,
// the three in b and nine cross entries.
void make_ranks() {
    for(int mask=0;mask<32768;mask++) {
        int cols[6]={}, basis[6]={}, h=0;
        for(int s:{0,3}) for(int t=0;t<3;t++,h++) if(bit(mask,h)) {
            int i=s+(t+1)%3,j=s+(t+2)%3;
            cols[i]^=1<<j; cols[j]^=1<<i;
        }
        for(int i=0;i<3;i++)for(int j=3;j<6;j++,h++)if(bit(mask,h)) {
            cols[i]^=1<<j; cols[j]^=1<<i;
        }
        for(int v:cols)while(v){
            int j=__builtin_ctz(v);
            if(!basis[j]) { basis[j]=v; gramrank[mask]++; break; }
            v^=basis[j];
        }
    }
}
int gram(int g,int i,int j,int d) {
    if(g) return 28;
    int h[8],r=64;
    for(int z=0;z<8;z++){
        int common=(z>>(i+j))&((1<<d)-1);
        int a=(z&((1<<i)-1)) | (common<<i);
        int b=((z>>i)&((1<<j)-1)) | (common<<j);
        h[z]=a|(b<<3);
    }
    for(int t=0;t<32768;t++){
        int w=8;
        for(int v:h)w+=gramrank[t^v];
        r=min(r,w);
    }
    return r;
}
void energy(int g,int i,int j,int d,int k,const Spectrum& f) {
    Spectrum a=f;transform(a);
    int p=gram(g,i,j,d);
    I price=224*p;
    for(int z=64;z<=288;z+=16){
        Spectrum b{};
        I n=0;
        for(int l=0;l<512;l++)if(abs(a[l])>=z){
            b[l]=a[l]>0?1:-1;
            n+=18*abs(a[l])-1024;
        }
        if(n<=0)continue;
        transform(b);
        int v=0;
        for(int l=0;l<512;l++)v=max(v,f[l]*b[l]);
        assert(v>0);
        price=max(price,192*p+4*n/v);
    }
    int m=256;
    for(int l:a)m=min(m,256-abs(l)/2);
    if(g){
        assert(m>=184 && price>=6272);
    } else {
        const int costs[]={8960,8704,5632,4928};
        const int minima[]={112,160,192,224};
        int r=i+j+d;
        assert(m>=minima[r] && price>=costs[r]);
        if(!r && k)assert(m>=144); if(!r && k>=2)assert(m>=176);
        if(!r&&k<=1)assert(price>=13670);
        if(r==2&&m==192)assert(i==1&&j==1&&k==0);
        if(r==1&&m==160)assert(i==1&&k==0&&price>=13568);
        if(r==2&&j+d<=1&&d==0&&k==0)assert(price>=9728);
        if(r==1)for(int l:a)assert(l%32==0);
        if(r==0&&k==0)for(int l:a)assert(abs(l)==288||abs(l)<=96);
    }
}
void check_ranks(){
    int costs[]={8960,8704,5632,4928};
    int minima[]={112,160,192,224};
    for(int q=0;q<65536;q++){
        int x=q,m=0,cost=0;
        int f[4],j[4],sig=0;
        for(int i=0;i<4;i++){
            j[i]=x%4;x/=4;m+=minima[j[i]];sig=10*sig+j[i];
            f[i]=x%4;x/=4;
            cost+=i?costs[f[i]]:112*minima[f[i]];
        }
        if(!is_sorted(j,j+4))continue;
        bool ok=true;
        for(int h=1;h<4;h++){
            int lo=0,hi=6;
            for(auto t:{f,j})for(int i=0;i<4;i++){
                lo=max(lo,abs(t[i]-t[i^h]));
                hi=min(hi,t[i]+t[i^h]);
            }
            if(lo>hi)ok=false;
        }
        if(!ok)continue;
        int w=(106240-cost)/896*8;
        if(w<648||w<m)continue;
        if(!f[0]){
            assert((sig==22||sig==122||sig==1111||sig==1112)&&w<=680);
            if(sig==22||sig==122)assert(w<=656);
        }else assert(f[0]==1&&sig==1111&&w<=656);
    }
}
int test(int g,int i,int j,int d,int k) {
    Spectrum s{};
    for(int t=0;t<512;t++) {
        int a=t&7,b=(t>>3)&7,u=t>>6;
        int f=(a==0)^(b==0)^(g&bit(u,1)&bit(u,2));
        for(int z=0;z<i;z++)f^=bit(a,z)&bit(u,z);
        for(int z=0;z<j;z++)f^=bit(b,z)&bit(u,i+z);
        for(int z=0;z<d;z++)f^=(bit(a,i+z)^bit(b,j+z))&bit(u,i+j+z);
        for(int z=0;z<k;z++)f^=bit(a,i+d+z)&bit(b,j+d+z);
        s[t]=1-2*f;
    }
    energy(g,i,j,d,k,s);
    const auto flats=planes(s);
    assert(flats.size()==196);
    transform(s);
    int m=256;
    for(int& t:s) {
        t=abs(t);
        m=min(m,256-t/2);
        assert(t%16==0 && t<=288);
    }
    int weights[]={0,0,32,64,92};
    int count=0;
    for(int y=0;y<512;y++) for(int x=0;x<=y;x++) {
        if((x^y)<y) continue;
        count++;
        I total=0;
        for(const auto& p:flats) {
            int u=p.residue[x],v=p.residue[y];
            int e=(!u&&!v)?0:(u&&v&&u!=v)?2:1;
            assert(p.r+e<=4);
            total+=weights[p.r+e]+weights[p.r+max(e,1)];
        }
        I start=24+m/2;
        I denom=98*max(784LL,1024-start);
        I lower=(7*448+m+16+12*start)*denom+12*784*max(0LL,total-98*start);
        if(lower>6656*denom)continue;
        int hist[55]={};
        for(int t=0;t<512;t++) {
            int a=s[t]/16,b=s[t^x]/16,c=s[t^y]/16;
            hist[a+b+c]++; hist[abs(a+b-c)]++; hist[abs(a-b+c)]++; hist[abs(a-b-c)]++;
        }
        int upper=-256,rem=1244;
        for(int z=54;z>0 && rem;z--) {
            int taken=min(rem,hist[z]);
            upper+=2*taken*z; rem-=taken;
        }
        assert(lower>denom*upper);
    }
    return count;
}
int main(){
    make_ranks(); check_ranks();
    int rows=0,count=0;
    for(int g:{0,1})for(int i=0;i<=3;i++)for(int j=0;j<=i;j++)
        for(int d=0;d<=3-i-j-2*g;d++)for(int k=0;k<=3-i-d;k++) {
            count+=test(g,i,j,d,k); rows++;
        }
    int subspaces=1+511+511*510/6;
    assert(rows==37 && count==rows*subspaces);
    cout<<"Split six-coordinate cubic, 512 <= w <= 640. Checked "<<rows<<" forms, "
        <<subspaces<<" index subspaces each.\n";
}
