// Six-bit moment and affine-distance comparisons, see end584.md.
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
constexpr W FULL=~W(0);
W slope[128],quad[32768],square4[32768],powers[64];
int columns[64];
int wt(W w){return __builtin_popcountll(w);}
int moment(W w){
    int r=0;
    for(;w;w&=w-1)r^=columns[__builtin_ctzll(w)];
    return r;
}
// A lower bound from the Gram matrix of the seven affine evaluations.
int bound(int w){
    int R[7]={w&127},p[7]={},a=0,s=7;
    for(int i=1;i<=6;i++)if(w>>i&1)R[i]|=1+(1<<i);
    for(int i=2;i<=6;i++)for(int j=1;j<i;j++,s++)
        if(w>>s&1)R[i]|=1<<j,R[j]|=1<<i;
    for(int h:R)while(h){
        int j=__builtin_ctz(h);
        if(!p[j]){p[j]=h;a++;break;}
        h^=p[j];
    }
    return a+(a&&!(w&127)?2:0);
}
void init(){
    W pairs[15]={};
    for(int y=0;y<64;y++){
        W p=powers[y]=W(1)<<y;
        for(int f=0;f<128;f++)if(__builtin_parity(y&f)^(f>>6))slope[f]|=p;
        int col=1|(y<<1),j=0;
        for(int b=1;b<6;b++)for(int a=0;a<b;a++,j++)if((y>>a)&(y>>b)&1)
            col|=1<<(7+j),pairs[j]|=p;
        columns[y]=col;
    }
    for(int g=1;g<32768;g++){
        int h=g&(g-1);
        W add=pairs[__builtin_ctz(g)];
        quad[g]=quad[h]^add;
        square4[g]=square4[h]^(quad[h]&add);
    }
}
int distance(W w){
    int a=32;
    for(int f=0;f<64;f++)a=min(a,min(wt(w^slope[f]),64-wt(w^slope[f])));
    return a;
}
// First four quantities are the 0 and 1 label corrections for two blocks.
struct Rec{int j,f,t,u,g,h,price;};
vector<Rec> masks(int k,const array<W,4>& target,int j,int f){
    vector<Rec> res;
    int n=k==2?3:1,m=6-n;
    // For each number of flipped signs, keep all polars whose contribution can fit.
    vector<pair<int,int>> costs[4];
    for(int g=0;g<32768;g++){
        int a=distance(quad[g]^target[0]),b=distance(quad[g]^target[1]);
        int c=distance(quad[g]^target[2]),d=distance(quad[g]^target[3]);
        if(k==2){
            for(int t=0;t<=n;t++){
                int cost=(n-t)*a+t*b;
                if(cost<=21)costs[t].push_back({g,cost});
            }
        }else{
            for(int t=0;t<=n;t++)for(int u=0;u<=m;u++)if((t+u)&1){
                int v=(n-t)*a+t*b+(m-u)*c+u*d;
                if(v<=21)res.push_back({j,f,t,u,g,g,v});
            }
        }
    }
    if(k==2){
        for(int h=0;h<32768;h++){
            int c=distance(quad[h]^target[2]),d=distance(quad[h]^target[3]);
            for(int u=0;u<=m;u++){
                int cost=(m-u)*c+u*d;
                if(cost>21)continue;
                for(int t=0;t<=n;t++)if((t+u)&1)for(auto [g,v]:costs[t])
                    if(cost+v<=21)res.push_back({j,f,t,u,g,h,cost+v});
            }
        }
    }
    return res;
}
int wsum(W w){
    int r=0;
    for(int i=0;i<64;i++)r+=abs(64-2*wt(w^slope[i]));
    return r;
}
void checkZ(int k){
    int n=k==2?3:1,m=6-n,regular=k==2?9:10;
    W A,T[64][4];
    cin>>A;
    for(auto &row:T)for(W &w:row)cin>>w;
    assert(cin && wt(A)==(k==2?8:10));
    int cnt=0;
    // A rank-three flat carries at most four or five points of A.
    for(int i=1;i<64;i++)for(int j=i+1;j<64;j++)for(int h=j+1;h<64;h++){
        if(i^j^h){
            for(int c=0;c<8;c++){
                W flat=slope[i+64*(c&1)]&slope[j+64*(c>>1&1)]&slope[h+64*(c>>2&1)];
                assert(wt(A&flat)<= (k==2?4:5));
            }
        }
    }
    for(int i=1;i<64;i++){
        assert((A&slope[i]) && (A&~slope[i]));
        for(int j=i+1;j<64;j++)for(int c=0;c<4;c++){
            W flat=slope[i+64*(c&1)]&slope[j+64*(c>>1)];
            assert(wt(A&flat)<=(k==2?8:7));
        }
    }
    map<int,W> S;
    set<int> one;
    for(W w=A;;w=(w-1)&A){
        int v=moment(w);
        if(!(v&127)){
            assert(!S.count(v>>7));
            S[v>>7]=w;
        }
        for(int y=0;y<64;y++)if(!(A>>y&1)){
            int code=v^columns[y];
            if(!(code&127))one.insert(code>>7);
        }
        if(!w)break;
    }
    for(auto [j,s]:S)one.erase(j);
    int lo1=100,lo0=100,lists=0;
    for(int j:one)S[j]=FULL;
    for(auto [j,s]:S)for(int f=0;f<64;f++){
        int r[4],lo=100;
        for(int i=0;i<4;i++)r[i]=bound(moment(T[f][i])^(j<<7));
        for(int t=0;t<=n;t++)for(int u=0;u<=m;u++)if((t+u)&1)
            lo=min(lo,(n-t)*r[0]+t*r[1]+(m-u)*r[2]+u*r[3]);
        if(s==FULL){lo1=min(lo1,lo+2*regular);continue;}
        lo0=min(lo0,lo);
        if(lo>21)continue;
        array<W,4> U;
        for(int i=0;i<4;i++)U[i]=T[f][i]^s;
        lists++;
        for(auto a:masks(k,U,j,f)){
            int t=a.t,u=a.u,g=a.g,h=a.h;
            cout<<k<<" J "<<j<<" slope "<<f<<" signs "<<t<<"/"<<u<<" polars "<<g<<"/"<<h<<" cost "<<a.price<<"\n";
            assert((t==0||t==n)&&(u==0||u==m));
            W left[2]={s^quad[g],s^quad[h]};
            int total=regular*wt(s);
            for(int b=0;b<2;b++){
                W z=T[f][2*b+(b?int(u>0):int(t>0))];
                int d=distance(left[b]^z);
                int count=0;
                for(W l:slope)if(wt(left[b]^l^z)<=d+21-a.price){
                    count++;
                    total+=(b?m:n)*wt(left[b]^l);
                    if(!g&&!h)assert(!l);
                }
                assert(count==1);
            }
            if(g||h){assert(total>=166);continue;}
            if(k==2)assert(j==0&&((f==1&&!t&&u==3)||(f==2&&t==3&&!u)));
            if(k==3)assert(f==1&&t==1&&u==0&&(!s||s==15||s==0x1111||s==0x1000100010001ull));
            cnt++;
        }
    }
    cout<<"Class "<<k<<" zero-cost forms "<<S.size()-one.size()<<" unit-cost forms "<<one.size()
        <<" floors "<<lo0<<" and "<<lo1<<" lists "<<lists<<" templates "<<cnt<<endl;
    assert(lo1>21 && lo0>=(k==2?10:5) && cnt==(k==2?2:4));
}
void checkX(){
    W A,Q;
    cin>>A>>Q;
    assert(cin && A==0x100010001111Full);
    int cnt[32768]={},u[32768]={},b[32768]={};
    map<int,int> stats;
    map<int,int> maxima;
    int mixed=0;
    for(int g=0;g<32768;g++)for(W f:slope){
        W k=quad[g]^f;
        int r=bound(moment(1^square4[g]^(k&(A^Q))));
        int w=wt(A^k);
        if(!r){
            assert(!cnt[g]);
            cnt[g]++;
            u[g]=w;
            stats[w]++;
            maxima[w]=max(maxima[w],wsum(A^k));
        }
        if(r==1)b[g]=max(b[g],w);
    }
    for(int g=0;g<32768;g++)if(cnt[g]){
        int h=g^16417;
        if(b[h])mixed=max(mixed,8*u[g]+7*b[h]+56);
    }
    for(auto [w,n]:stats)cout<<"Ordinary D weight "<<w<<" masks "<<n<<" absolute sum at most "<<maxima[w]<<endl;
    cout<<"Mixed total D at most "<<mixed<<endl;
    assert(stats.size()==3&&stats.count(12)&&stats.count(20)&&stats.count(28));
    assert(mixed<440&&maxima[20]<=352&&maxima[28]<=368);
}
int main(){
    init();
    checkZ(2);
    checkZ(3);
    checkX();
}
